"""Read original vector curves and six phase-space rasters from arXiv:2409.01742."""
import hashlib
import sys
import numpy as np
from pypdf import PdfReader
import pdfplumber

HASH = "a74842cd77074c534c72b0bc16f19d5c8c6c44b071a7b26ff6498dc9a923d4b0"


def snapshot(image, bar, stride):
    # The PDF stores grayscale arrays with a separate nonlinear palette in each figure.
    strip = np.asarray(bar)[:,bar.width//2,0]
    brightness = np.arange(256)
    positions = np.array([np.flatnonzero(strip==k).mean() if np.any(strip==k) else np.nan for k in brightness])
    mask = np.isfinite(positions)
    level = 1 - np.interp(brightness,brightness[mask],positions[mask])/(len(strip)-1)
    level[0], level[-1] = 1., 0.
    assert np.all(np.diff(level) <= 0)
    pix = np.asarray(image)[::stride,::stride,0]
    nv,nx = pix.shape
    # Uniform pixel cells on a symmetric velocity window. Kin ratios are scale invariant.
    dv = 8/nv
    v = (np.arange(nv)+0.5)*dv-4
    levels = level[:-1] - level[1:]
    total_l = np.zeros(255)
    local_min = np.zeros(255)
    bulk = np.zeros(255)
    kinetic = np.zeros(255)
    for begin in range(0,nx,128):
        chunk = pix[:,begin:begin+128]
        ncol = chunk.shape[1]
        keys = (chunk.astype(int) + 256*np.arange(ncol)).ravel()
        def histogram(weight):
            data = np.broadcast_to(np.asarray(weight)[:,None],chunk.shape)
            bins = np.bincount(keys,weights=data.ravel(),minlength=ncol*256)
            return np.cumsum(bins.reshape(ncol,256),axis=1)[:,:255]*dv
        width = histogram(np.ones(nv))
        momentum = histogram(v)
        raw2 = histogram(v*v+dv*dv/12)
        total_l += width.sum(axis=0)/nx
        local_min += (width**3/24).sum(axis=0)/nx
        bulk += np.divide(momentum**2,2*width,out=np.zeros_like(width),where=width>0).sum(axis=0)/nx
        kinetic += raw2.sum(axis=0)/(2*nx)
    ground = levels @ (total_l**3/24)
    total = levels @ kinetic
    spatial = levels @ local_min - ground
    flow = levels @ bulk
    shape = total - ground - spatial - flow
    terms = np.array([ground,spatial,flow,shape])/total
    assert min(terms)>-1e-10 and np.isclose(terms.sum(),1)
    mass = levels @ total_l
    c2 = (level[:-1]**2-level[1:]**2) @ total_l / mass**2
    cuts = []
    for threshold in (0.1,0.2,0.4):
        cuts.append(np.maximum(0,level[:-1]-np.maximum(level[1:],threshold*mass)) @ total_l / mass)
    return [*terms,c2,*cuts]


def original_curve(page, pair, time):
    # Independent reference, horizontal axis labeled 0 and 3000, two colored reference lines at 0 and 1.
    frame = [l for l in page.lines if 330 < l['x0'] < 341 and l['x1']>530 and 65<l['top']<161 and abs(l['bottom']-l['top'])<1e-8]
    x0 = min(l['x0'] for l in frame)
    x3000 = min(l['x1'] for l in frame)
    y1,y0 = sorted(l['top'] for l in frame if l['x1']>x3000+5)
    curves = [c for c in page.curves if c['stroking_color']==0 and c['x0']>330 and c['x1']>530 and c['top']<125 and c['bottom']<160 and c.get('dash') and len(c['dash'][0])==(4 if pair else 2)]
    assert len(curves)==1
    points = np.asarray(curves[0]['pts'])
    xx=x0+time*(x3000-x0)/3000
    assert points[0,0] <= xx <= points[-1,0]
    return (y0-np.interp(xx,points[:,0],points[:,1]))/(y0-y1)


def main(filename):
    with open(filename,'rb') as handle:
        assert hashlib.file_digest(handle,'sha256').hexdigest()==HASH
    pdf=PdfReader(filename)
    with pdfplumber.open(filename) as doc:
        page=doc.pages[6]
        print("species,time,stride,ground,spatial_width,layer_flow,layer_shape,C2,A01,A02,A04,original_EG_over_Etot")
        for species,pn in [('electron',1),('pair',5)]:
            images=list(pdf.pages[pn].images)
            for i,t in enumerate((50,500,2500)):
                for stride in (1,3):
                    a=snapshot(images[i].image,images[3].image,stride)
                    ratio=original_curve(page,species=='pair',t)
                    print(f"{species},{t},{stride},"+",".join(f"{z:.6f}" for z in [*a,ratio]))


if __name__=="__main__":
    main(sys.argv[1])
