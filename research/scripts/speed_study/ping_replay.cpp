// Research adapter: ray geometry comes from the native planner. A three-ping
// window measures actual same-beam spacing on both sides of each observation.
#include "offline/acoustic.hpp"
#include <algorithm>
#include <array>
#include <stdexcept>
using namespace offline::acoustic;
namespace {
constexpr double rad = 0.017453292519943295;
struct Echo {
    Vec point;
    int bin = -1;
    double footprint = missing, range_ratio = missing;
};
Vec projected(Vec v, Vec d, Vec n) { return v - d*(dot(n,v)/dot(n,d)); }
}

// poses: s,x,y,z,yaw,payload_pitch,is_survey; missing z breaks the ping chain.
// model: sector endpoints, beamwidths, range limits, footprint limits,
// sampling limits, central-ray standoff and its tolerance (all in SI except angles).
// out: seen, joint score, best survey score, station of best survey hit,
// limiting gate of best joint hit, minimum footprint ratio over scored hits.
extern "C" int pulse_replay(int rows,int cols,const double *transform,const double *z,
    const unsigned char *target,const unsigned char *rect,int beams,const double *m,
    int count,const double *poses,double *out) {
    try {
        int cells=rows*cols;
        Grid g{rows,cols,transform[0],transform[1],transform[2],transform[3],
               {z,z+cells},{target,target+cells},{rect,rect+cells}};
        std::vector<double> ca(beams),sa(beams);
        for(int j=0;j<beams;++j) {
            double angle=rad*(m[0]+(m[1]-m[0])*j/(beams-1));
            ca[j]=std::cos(angle); sa[j]=std::sin(angle);
        }
        std::array<std::vector<Echo>,3> fan;
        for(auto &f:fan) f.resize(beams);
        for(int i=0;i<=count;++i) {
            auto &next=fan[i%3];
            std::fill(next.begin(),next.end(),Echo{});
            if(i<count && std::isfinite(poses[7*i+3])) {
                const double *p=poses+7*i;
                Vec origin{p[1],p[2],p[3]},f{std::cos(p[4]),std::sin(p[4]),0},right{f.y,-f.x,0};
                Vec bore{f.x*std::sin(p[5]),f.y*std::sin(p[5]),-std::cos(p[5])};
                Vec along{f.x*std::cos(p[5]),f.y*std::cos(p[5]),std::sin(p[5])};
                Hit central=first_hit(g,origin,bore,m[10]+m[11]+1e-7);
                if(central.state==RayState::hit && std::abs(central.range-m[10])<=m[11]){
                    for(int j=0;j<beams;++j){
                        Vec d=right*sa[j]+bore*ca[j];
                        auto hit=first_hit(g,origin,d,m[5]);
                        if(hit.state!=RayState::hit)continue;
                        int bin=g.bin(hit.point);
                        if(bin<0 || !g.target[bin])continue;
                        auto &e=next[j]; e.bin=bin; e.point=hit.point;
                        out[bin*6]=1;
                        if(!std::isfinite(dot(hit.normal,d)) || dot(hit.normal,d)>=-1e-10)continue;
                        Vec a=projected(along,d,hit.normal)*(hit.range*m[2]*rad);
                        Vec c=projected(right*ca[j]-bore*sa[j],d,hit.normal)*(hit.range*m[3]*rad);
                        double aa=dot(a,a),cc=dot(c,c),disc=std::hypot(aa-cc,2*dot(a,c));
                        e.footprint=std::max(std::sqrt((aa+cc+disc)/2)/m[6],
                                            std::sqrt(std::max(0.,(aa+cc-disc)/2))/m[7]);
                        e.range_ratio=std::max(m[4]/hit.range,hit.range/m[5]);
                    }
                }
            }
            if(i<2) continue;
            const auto &prev=fan[(i+1)%3], &curr=fan[(i+2)%3];
            for(int j=0;j<beams;++j){
                const auto &e=curr[j], &left=curr[j ? j-1:1], &right=curr[j+1<beams ? j+1:j-1];
                if(!std::isfinite(e.footprint) || prev[j].bin<0 || next[j].bin<0 ||
                   left.bin<0 || right.bin<0)continue;
                std::array<double,4> ratio{e.footprint,
                    std::max(norm(prev[j].point-e.point),norm(next[j].point-e.point))/m[8],
                    std::max(norm(left.point-e.point),norm(right.point-e.point))/m[9],e.range_ratio};
                auto worst=std::max_element(ratio.begin(),ratio.end());
                auto *b=out+6*e.bin; double score=*worst;
                if(score<b[1]){b[1]=score;b[4]=worst-ratio.begin();}
                if(poses[7*(i-1)+6] && score<b[2]){b[2]=score;b[3]=poses[7*(i-1)];}
                b[5]=std::min(b[5],e.footprint);
            }
        }
        return 0;
    } catch (...) {return 1;}
}
