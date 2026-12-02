"""Interpolate native terrain-following wind and integrate 3D streamlines with RK2."""
import numpy as np
from scipy.stats import qmc

CELL=500.
def grid_bilinear(array,xy,offset,n):
    uv=np.clip(xy/CELL-offset,0,n-1-1.e-9)
    i,j=np.floor(uv).astype(int).T
    wx,wy=(uv-np.floor(uv)).T
    # Return one tuple of vertex weights per parcel. Each source row is south-to-north.
    def weight(a):
        return a.reshape((len(a),)+(1,)*(array.ndim-2))
    return (weight((1-wx)*(1-wy))*array[j,i]+weight(wx*(1-wy))*array[j,i+1]
          +weight((1-wx)*wy)*array[j+1,i]+weight(wx*wy)*array[j+1,i+1])

class Wind:
    def __init__(self,c,u,g):
        self.level_z=np.moveaxis(c[:,:,:,2],0,2)
        self.values=np.moveaxis(u,0,2)
        self.ground=g
    def surface(self,xy):
        return grid_bilinear(self.ground,xy,0,61)
    def velocity(self,xyz):
        z=grid_bilinear(self.level_z,xyz[:,:2],.5,60)
        u=grid_bilinear(self.values,xyz[:,:2],.5,60)
        lo=np.clip(np.sum(z<=xyz[:,2,None],axis=1)-1,0,11)
        inds=np.arange(len(lo))
        rz=np.clip((xyz[:,2]-z[inds,lo])/(z[inds,lo+1]-z[inds,lo]),0.,1.)
        return u[inds,lo]*(1-rz[:,None])+u[inds,lo+1]*rz[:,None]
    def rk2(self,start,dt):
        return start+dt*self.velocity(start+dt*.5*self.velocity(start))

def integrate(c, u, ground):
    wind = Wind(c,u,ground)
    seeds = qmc.Halton(d=3, scramble=True, seed=182).random(44)
    xy = (seeds[:,:2]*.94+.03)*30000
    initial = np.column_stack((xy,wind.surface(xy)+55+seeds[:,2]**1.5*450))
    halves = []
    for sign in (-1,1):
        p = initial.copy()
        live = np.ones(len(p),dtype=bool)
        points = [p.copy()]
        for step in range(240):
            p = wind.rk2(p,sign*10)
            live &= (p[:,:2]>=10).all(axis=1)&(p[:,:2]<=29990).all(axis=1)
            live &= (p[:,2] > wind.surface(p[:,:2])+10)&(p[:,2]<2390)
            if (step+1)%4==0:
                points.append(np.where(live[:,None],p,np.nan))
        halves.append(np.array(points))
    tracks = np.concatenate((halves[0][:0:-1],halves[1]),axis=0)
    paths = []
    for col in range(len(initial)):
        p=tracks[:,col,:]
        p=p[np.isfinite(p).all(axis=1)]
        if len(p)<4:
            continue
        v=np.linalg.norm(wind.velocity(p),axis=1)
        paths.append({"points":np.column_stack((p.round(1),v.round(3))).tolist()})
    return paths
