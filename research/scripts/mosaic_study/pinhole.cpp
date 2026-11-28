// Geometric sensor model for the Case 1 replay. Use the planner's own first-hit
// implementation so that optical rays, like sonar beams, cannot cross missing DEM.
#include "offline/acoustic.hpp"
#include <algorithm>
#include <cmath>
using namespace offline::acoustic;

extern "C" Grid* make_grid(int rows, int cols, const double* geo,
                           const double* z, const unsigned char* rect) {
    Grid* g = new Grid{rows,cols,geo[0],geo[1],geo[2],geo[3],{},{},{}};
    g->z.assign(z,z+rows*cols);
    g->rect.assign(rect,rect+rows*cols);
    return g;
}
extern "C" void free_grid(Grid* grid) { delete grid; }

static Vec vec(const double* x) { return {x[0],x[1],x[2]}; }
struct Pixel { double u,v,depth; };
static Pixel project(const double* pose, Vec q, const double* k) {
    Vec d=q-vec(pose);
    double depth=dot(d,vec(pose+9));
    return {k[0]*dot(d,vec(pose+3))/depth+k[2],
            k[1]*dot(d,vec(pose+6))/depth+k[3],depth};
}
enum Evidence { Outside, Unknown, Occluded, Range, Detail, Blur, Usable };

extern "C" void observe(const Grid* grid, const double* poses, const double* k,
                        int count, const double* patches, unsigned char* result) {
    // Poses are mid-, start-, and end-exposure optical frames in ENU.
    const Vec origin=vec(poses), right=vec(poses+3), down=vec(poses+6);
    for (int i=0;i<count;++i) {
        const Vec q=vec(patches+6*i), n=vec(patches+6*i+3);
        result[i]=Outside;
        if (!std::isfinite(q.z)) { result[i]=Unknown; continue; }
        Pixel p=project(poses,q,k);
        if (!(p.depth>0 && p.u>=-.5 && p.v>=-.5 && p.u<k[4]-.5 && p.v<k[5]-.5)) continue;
        Vec ray=q-origin;
        double r=norm(ray);
        if (r<k[6] || r>k[7]) { result[i]=Range; continue; }
        Vec d=ray*(1/r);
        Hit hit=first_hit(*grid,origin,d,r+1e-5);
        if (hit.state!=RayState::hit) { result[i]=Unknown; continue; }
        if (hit.range<r-1e-5) { result[i]=Occluded; continue; }
        double cosine=dot(n,d);
        if (!(cosine < -1e-9)) { result[i]=Detail; continue; }
        // Differentiate ray/plane intersection per image pixel. The largest
        // singular value measures the worst pixel direction, including shear.
        Vec a=(right-d*(dot(n,right)/cosine))*(p.depth/k[0]);
        Vec b=(down-d*(dot(n,down)/cosine))*(p.depth/k[1]);
        double aa=dot(a,a), bb=dot(b,b), ab=dot(a,b);
        double gsd=std::sqrt(.5*(aa+bb+std::hypot(aa-bb,2*ab)));
        if (gsd>k[8]) { result[i]=Detail; continue; }
        Pixel start=project(poses+12,q,k), end=project(poses+24,q,k);
        if (!(start.depth>0 && end.depth>0)) { result[i]=Unknown; continue; }
        result[i]=std::hypot(end.u-start.u,end.v-start.v)>k[9] ? Blur : Usable;
    }
}
