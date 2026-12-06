"""Basit isin-izleme goruntuleyici (ortografik), kilavuz ve denetim gorselleri icin."""
import numpy as np, trimesh

def kamera(az, el):
    """az: 0 = sagdan (+x), 90 = onden (+y), 180 = soldan; el: yukselme (derece)."""
    a, e = np.radians(az), np.radians(el)
    d = np.array([np.cos(a)*np.cos(e), np.sin(a)*np.cos(e), np.sin(e)])   # merkezden kameraya
    up = np.array([0, 0, 1.0])
    if abs(d[2]) > .995: up = np.array([0, 1.0, 0])
    r = np.cross(up, d); r /= np.linalg.norm(r)
    u = np.cross(d, r)
    return d, r, u

def render(mesh, renk, az, el, px=700, merkez=None, yari=None, duz=True, kenar=True, zemin=255, hep=False):
    """renk: (F,3) yuz renkleri, (V,3) kose renkleri ya da f(nokta, yuz)->renk."""
    d, r, u = kamera(az, el)
    V = mesh.vertices
    if merkez is None: merkez = (V.max(0)+V.min(0))/2
    if yari is None:
        yari = 1.04*max(np.abs((V-merkez)@r).max(), np.abs((V-merkez)@u).max())
    ss = 2; n = px*ss
    t = (np.arange(n)+.5)/n*2-1
    X, Y = np.meshgrid(t*yari, -t*yari)
    O = merkez + X.ravel()[:, None]*r + Y.ravel()[:, None]*u + d*1000
    D = np.broadcast_to(-d, O.shape)
    inter = trimesh.ray.ray_pyembree.RayMeshIntersector(mesh)
    loc, ri, tri = inter.intersects_location(O, D, multiple_hits=False)
    img = np.full((n*n, 3), float(zemin)); fid = np.full(n*n, -1)
    if callable(renk): c = renk(loc, tri)
    elif len(renk) == len(mesh.faces): c = renk[tri]
    else:
        b = trimesh.triangles.points_to_barycentric(mesh.triangles[tri], loc)
        c = (renk[mesh.faces[tri]]*b[:, :, None]).sum(1)
    if duz: N = mesh.face_normals[tri]
    else:
        b = trimesh.triangles.points_to_barycentric(mesh.triangles[tri], loc)
        N = (mesh.vertex_normals[mesh.faces[tri]]*b[:, :, None]).sum(1)
        N /= np.linalg.norm(N, axis=1)[:, None]
    L = d*.75+u*.55-r*.35; L /= np.linalg.norm(L)
    s = .45+.55*np.clip(N@L, 0, 1)
    img[ri] = np.clip(c*s[:, None], 0, 255); fid[ri] = tri
    if kenar and duz:
        F = fid.reshape(n, n)
        m = np.zeros((n, n), bool)
        m[:, 1:] |= F[:, 1:] != F[:, :-1]; m[1:] |= F[1:] != F[:-1]
        img.reshape(n, n, 3)[m] *= .55
    im = img.reshape(px, ss, px, ss, 3).mean((1, 3))
    return im.astype(np.uint8)
