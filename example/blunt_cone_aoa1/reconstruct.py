"""Rebuild a steady-start data set from the four archived LASTFit Part I nose pieces.
No external CFD/VTK package is needed. Array order in memory is (k,j,i,component).
"""
from pathlib import Path
import argparse
import hashlib
import re
import struct
import numpy as np

EXPECTED = (
    "bdbcc3eb0b2112ffb28d4e561189300774bd05bbf0e2ea12296c6f15e31a3547",
    "4a6f289b5a1264b1b2489428f087de49baac20f718c6b37ec00eff28f74f573e",
    "8950c03d9783122306a2007a9502eeab295968c5a314d6985cb2b1cc631916dc",
    "63e937cc79eedeb2a730d46cc453d64eade27c24886510ec623121a5c95c794f",
)
FIELDS = ["Rho", "U", "V", "W", "P", "T"] + ["dU"+str(i) for i in range(1,6)]

def load_pieces(folder, frame=240, *, pinned=True, audit=False):
    a = np.full((41,101,31,14), np.nan)
    count = np.zeros(a.shape[:-1], dtype=int)
    seam = np.zeros(14)
    for r in range(4):
        path = Path(folder)/f"RESU_Part_{frame:08d}_{r:05d}.vts"
        b = path.read_bytes()
        if pinned and hashlib.sha256(b).hexdigest() != EXPECTED[r]:
            raise ValueError(f"Unexpected archive piece {path}")
        pos = b.index(b"_", b.index(b"<AppendedData"))+1
        head = b[:pos].decode("ascii")
        if 'byte_order="LittleEndian"' not in head or 'header_type="UInt64"' not in head:
            raise ValueError("Wrong VTK encoding")
        i, end, j, yend, k, kend = map(int,re.search(r'Piece\s+Extent=\s*"([^"]+)',head)[1].split())
        if (j, yend)!=(1,101) or not (0<=i<=end<=30 and 1<=k<=kend<=41):
            raise ValueError("Unexpected extent")
        tags = re.findall(r'<DataArray\b[^>]+>',head)
        if re.findall(r'Name="([^"]+)"',head) != FIELDS or len(tags)!=12:
            raise ValueError("Unexpected field list")
        sl = np.s_[k-1:kend,:,i:end+1]
        part = np.empty_like(a[sl])
        for m,tag in enumerate(tags):
            of = pos+int(re.search(r'offset="\s*(\d+)',tag)[1])
            size, = struct.unpack_from("<Q", b, of)
            arr = part[...,:3] if m==0 else part[...,m+2]
            # The archived Points prefix is 4x its payload length. Trust the
            # independently verified adjacent offsets only for the pinned files.
            if m == 0 and pinned and size == 16*arr.size:
                next_of = pos+int(re.search(r'offset="\s*(\d+)',tags[1])[1])
                size = next_of-of-8
            if size != 4*arr.size or 'type="Float32"' not in tag:
                raise ValueError("Wrong VTK payload")
            arr[:] = np.frombuffer(b, "<f4", arr.size, of+8).reshape(arr.shape)
        filled = count[sl]>0
        if filled.any():
            seam = np.maximum(seam, np.max(abs(a[sl][filled]-part[filled]), axis=0))
        # Keep the owner, since the VTS output also includes extra points for visualization.
        xi = np.arange(i,end+1); zi = np.arange(k,kend+1)
        owner = (((xi-1)//15 == r%2)[None,None,:] & ((zi-1)//20 == r//2)[:,None,None])
        np.copyto(a[sl],part,where=(owner|~filled)[...,None])
        count[sl] += 1
    if np.min(count)<1 or not np.isfinite(a[:40,:,1:]).all():
        raise ValueError("Incomplete physical data")
    if audit:
        print("Overlap", seam)
        print("Periodic",np.max(abs(a[40,:,1:]-a[0,:,1:]), axis=(0,1)))
        print("Pole",np.max(abs(a[:40,:,0]-np.roll(a[:40,:,1],20,axis=0)),axis=(0,1)))
    return a[:40,:,1:].copy()

def geometry():
    theta = (-1 + np.arange(30,60)*(2/59))*(np.pi/2 - 5*np.pi/180)
    phi = (np.arange(40)/40)*2*np.pi
    n = np.empty((40,30,3))
    n[...,0] = -np.cos(theta)
    n[...,1] = np.sin(theta)*np.cos(phi[:,None])
    n[...,2] = np.sin(theta)*np.sin(phi[:,None])
    w = n.copy()
    w[...,0] += 1.
    u = (1+(-1 + np.arange(101)*2/100))/2
    t = 2*(1-np.tanh(.75))*u/(1-np.tanh(.75*u))-1
    ay = .2/(1-2*.2)
    eta = ay*(1+t)/(1+2*ay-t)
    return w,n,eta

def get_height(a, audit=False):
    # Each ray has just one unknown H. Intersect the intervals consistent with
    # Float32 rounding of all archived points on that ray.
    w,n,eta = geometry()
    b = a[...,:3].astype("<f4")
    lo = (b.astype(float)+np.nextafter(b,np.float32(-np.inf)).astype(float))/2
    hi = (b.astype(float)+np.nextafter(b,np.float32(np.inf)).astype(float))/2
    slope = eta[None,:,None,None]*n[:,None]
    m = (abs(slope)>1e-8)
    lower = np.divide(np.where(slope>0,lo,hi)-w[:,None],slope,
                      out=np.full_like(slope,-np.inf),where=m).max((1,3))
    upper = np.divide(np.where(slope>0,hi,lo)-w[:,None],slope,
                      out=np.full_like(slope,np.inf),where=m).min((1,3))
    if not (np.isfinite(lower).all() and np.isfinite(upper).all()
            and np.min(lower)>0 and (lower<=upper).all()):
        raise ValueError("Inconsistent shock coordinates")
    h = .5*(lower+upper)
    xyz = w[:,None]+slope*h[:,None,:,None]
    if audit:
        print("H interval",np.sum(lower>upper),np.quantile(upper-lower,[0,.5,1]))
        print("H residuals",np.max(abs(xyz-b)),np.sum(xyz.astype('<f4')!=b))
        print("H endpoint diff",np.max(abs(h-np.linalg.norm(b[:,-1].astype(float)-b[:,0],axis=-1))))
    return h,xyz

def estimate_velocity(a):
    # Use a post-shock velocity jump pointing towards upstream. Pressure gives
    # the magnitude of the incident normal Mach number relative to the shock.
    _,n,_ = geometry()
    f = np.array([np.cos(np.pi/180),np.sin(np.pi/180),0.])
    delta = a[:,-1,:,4:7]-f
    mag = np.linalg.norm(delta,axis=-1)
    ns = delta/mag[...,None]
    d = (ns*n).sum(-1)
    mn2 = 1+(50.4*a[:,-1,:,7]-1)*(2.4/2.8)
    rel = np.sqrt(mn2)/6
    vel = ((ns*f).sum(-1)+rel)/d
    error = mag-2*rel/2.4*(1-1/mn2)
    return vel,error

def conserved(a):
    q = np.empty_like(a[...,3:8])
    q[...,0] = a[...,3]
    q[...,1:4] = a[...,3:4]*a[...,4:7]
    q[...,4] = a[...,7]/(1.4-1) + .5*(q[...,1:4]*a[...,4:7]).sum(-1)
    return q

def rank_indices(rank):
    i = np.arange(-3,18) + 15*(rank%2)
    k = np.arange(-3,23) + 20*(rank//2)
    # Across the pole use the opposite meridian. Clamp the exterior outlet halo.
    return (k[:,None]+20*(i<0))%40, np.minimum(29,np.where(i<0,-1-i,i))[None,:]

def write_rank_files(dest,q,xyz,h,v):
    def put(file,field):
        data = np.ascontiguousarray(field,dtype="<f8").tobytes()
        marker = struct.pack("<i",len(data))
        file.write(marker + data + marker)
    dest.mkdir(parents=True,exist_ok=True)
    if list(dest.glob("SF_Results*")):
        raise FileExistsError(f"Restart files already exist in {dest}")
    for r in range(4):
        k,i = rank_indices(r)
        stem = dest/f"SF_Results{r:05d}"
        with stem.with_suffix(".flowsfg").open("xb") as f:
            put(f, q[k,:,i].transpose(0,2,1,3))
            for component in range(3):
                put(f, xyz[k,:,i,component].transpose(0,2,1))
        with stem.with_suffix(".shksfg").open("xb") as f:
            put(f,h[k,i])
            put(f,v[k,i])


def recover(folder, dest, audit=False):
    data = load_pieces(folder,audit=audit)
    h,xyz = get_height(data,audit=audit)
    v,err = estimate_velocity(data)
    q = conserved(data)
    eq = np.max(abs(50.4*data[...,7]/data[...,3] - data[...,8]))
    if (np.min(data[...,[3,7,8]])<=0 or not np.isfinite(v).all()
        or eq>2e-6 or np.max(abs(err))>1e-6 or np.max(abs(v))>2e-5):
        raise ValueError("Flow fields or shock jumps are inconsistent")
    write_rank_files(Path(dest),q,xyz,h,v)
    print("Reconstructed 4 flow and 4 shock files in",dest)
    print("ShockH range",float(h.min()),float(h.max()))
    print("Estimated ShockV range",float(v.min()),float(v.max()))
    print("Max velocity-jump mismatch",float(np.max(abs(err))))
    print("Max temperature mismatch",float(eq))

if __name__=="__main__":
    folder = Path(__file__).resolve().parent
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input",type=Path,default=folder/"output",help="Archived VTS directory")
    parser.add_argument("--dest",type=Path,default=folder/"restart_rebuilt",help="New restart directory")
    parser.add_argument("--audit",action="store_true",help="Print geometry and overlap checks")
    args = parser.parse_args()
    recover(args.input,args.dest,audit=args.audit)
