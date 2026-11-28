"""Upper bounds on bilinear terrain under a heading-dependent rectangular hull."""
import numpy as np


class Subcells:
    def __init__(self, grid, subdivisions=2):
        n=subdivisions
        z=grid.z
        self.dx=grid.affine.a/n;self.dy=-grid.affine.e/n
        self.west=grid.affine.c+.5*grid.affine.a
        self.north=grid.affine.f+.5*grid.affine.e
        ny,nx=np.array(z.shape)-1
        self.top=np.empty((ny*n,nx*n))
        self.valid=np.repeat(np.repeat(grid.rect[:-1,:-1].astype(bool),n,axis=0),n,axis=1)
        def height(u,v):
            return (1-v)*((1-u)*z[:-1,:-1]+u*z[:-1,1:])+v*((1-u)*z[1:,:-1]+u*z[1:,1:])
        for i in range(n):
            for j in range(n):
                self.top[i::n,j::n]=np.maximum.reduce([height((j+x)/n,(i+y)/n)
                                                        for x,y in [(0,0),(1,0),(0,1),(1,1)]])

    def clearance(self,origins,h,vehicle,hull,uncertain):
        half=np.asarray(hull["size_xyz_m"]["value"])/2+vehicle["minimum_hull_clearance_m"]["value"]
        center=np.asarray(hull["center_m"]["value"])
        angle_error=0.; vertical_rotation=0.
        if uncertain:
            tol={a["axis"]:a["tracking_tolerance"]["value"] for a in vehicle["axes"]}
            half+=np.array([tol[k] for k in ("surge","sway","heave")])
            reach=np.linalg.norm(abs(center)+half)
            angle_error=2*reach*np.sin(np.deg2rad(tol["yaw"]+tol["pitch"]+tol["roll"])/2)
            # Yaw does not change a vertical coordinate. Only the horizontal
            # lever arms rotate downward to first order (standard yaw-pitch-roll).
            vertical_rotation=((abs(center[0])+half[0])*np.sin(np.deg2rad(tol["pitch"]))+
                               (abs(center[1])+half[1])*np.sin(np.deg2rad(tol["roll"])))
        hx,hy=half[:2]+angle_error
        down=center[2]+half[2]+vertical_rotation
        assert center[2]+half[2]>=0 # upper bound used above for this study hull
        dx,dy=self.dx,self.dy
        w=int(np.ceil(np.hypot(hx,hy)/min(dx,dy)))+2
        offsets=np.arange(-w,w+1)
        yidx,xidx=(v.ravel() for v in np.meshgrid(offsets,offsets,indexing="ij"))
        result=np.full(len(h),np.nan)
        for start in range(0,len(h),32):
            sl=slice(start,start+32)
            c,s=np.cos(h[sl,None]),np.sin(h[sl,None])
            x=origins[sl,0,None]+center[0]*c+center[1]*s
            y=origins[sl,1,None]+center[0]*s-center[1]*c
            j=np.floor((x-self.west)/dx).astype(int)+xidx
            i=np.floor((self.north-y)/dy).astype(int)+yidx
            ex=self.west+(j+.5)*dx-x;ey=self.north-(i+.5)*dy-y
            # Separating-axis test on both rectangle axes and both raster axes.
            inside=((abs(ex)<=hx*abs(c)+hy*abs(s)+dx/2)&(abs(ey)<=hx*abs(s)+hy*abs(c)+dy/2)&
                    (abs(c*ex+s*ey)<=hx+abs(c)*dx/2+abs(s)*dy/2)&
                    (abs(s*ex-c*ey)<=hy+abs(s)*dx/2+abs(c)*dy/2))
            ok=(i>=0)&(j>=0)&(i<self.top.shape[0])&(j<self.top.shape[1])
            i=np.clip(i,0,self.top.shape[0]-1);j=np.clip(j,0,self.top.shape[1]-1)
            full=np.all(~inside|(ok&self.valid[i,j]),axis=1)
            maximum=np.max(np.where(inside,self.top[i,j],-np.inf),axis=1)
            result[sl]=np.where(full,origins[sl,2]-down-maximum,np.nan)
        return result
