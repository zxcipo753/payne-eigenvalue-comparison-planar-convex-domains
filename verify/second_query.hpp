#pragma once
#include "contact_cover.hpp"

namespace proof {
struct Query {
    static constexpr int count=64;
    Polygon rays=circle(count);
    double cosine[count],sine[count],weight[count];
    static constexpr double spread=.65,balance=2.;
    Query() {
        for(int pos=0;pos<count;++pos) {
            cosine[pos]=rays[pos].horizontal/double(grid);
            sine[pos]=rays[pos].vertical/double(grid);
            double vert=std::abs(sine[pos]);
            weight[pos]=.28+vert*vert+1.6*std::abs(cosine[pos])*vert;
        }
    }
    Point choose(const Outline &shape,const Polygon &inner,const Polygon &inside) const {
        if(shape.empty() || inner.empty())return {};
        for(auto point:shape)if(point.den<=0)return {};
        double high[count],low[count];
        auto project=[&](auto &polygon,double *result) {
            auto xy=[](auto point){
                if constexpr(std::is_same_v<decltype(point),Point>)return std::pair<double,double>(point.horizontal/double(grid),point.vertical/double(grid));
                else return std::pair<double,double>(point.hor/double(point.den),point.vert/double(point.den));
            };
            auto prev=xy(polygon.back());
            for(int pos=0;pos<count;++pos)result[pos]=1.;
            for(auto point:polygon) {
                auto next=xy(point);
                for(int pos=0;pos<count;++pos) {
                    double first=cosine[pos]*next.second-sine[pos]*next.first;
                    double second=sine[pos]*prev.first-cosine[pos]*prev.second;
                    double denominator=first+second;
                    if(first<0 || second<0 || denominator<=0 || !std::isfinite(denominator))continue;
                    double value=(prev.first*next.second-next.first*prev.second)/denominator;
                    if(!std::isfinite(value))continue;
                    result[pos]=std::clamp(value,1.,2.);
                }
                prev=next;
            }
        };
        project(inner,low);project(shape,high);
        double cost[count];
        for(int pos=0;pos<count;++pos) {
            double hor=std::abs(cosine[pos])*high[pos],vert=std::abs(sine[pos])*high[pos];
            double top=std::max(0.,1.15-hor*hor),side=std::max(0.,1.03-vert*vert);
            cost[pos]=weight[pos]*(1-spread)+spread*(.1+top*top*top*hor*hor*vert*vert*17+side*side*side*hor*hor*.8);
        }
        double best=0;
        Point choice={};
        for(int pos=0;pos<count;++pos) {
            double gap=high[pos]-low[pos];
            if(!std::isfinite(gap) || gap<.012)continue;
            for(double fraction:{.105,.18,.255,.35,.47,.6}) {
                Int ratio=std::llround(128*(low[pos]+gap*fraction));
                if(ratio<=128 || ratio>=256)continue;
                double radius=ratio/128.;
                double slope=std::sqrt(radius*radius-1),left=slope,right=slope;
                for(auto point:inside) {
                    double along=(point.horizontal*cosine[pos]+point.vertical*sine[pos])/grid;
                    double cross=(point.vertical*cosine[pos]-point.horizontal*sine[pos])/grid;
                    if(cross==0 || !std::isfinite(cross))continue;
                    double limit=(radius-along)/std::abs(cross);
                    if(!std::isfinite(limit))continue;
                    if(cross>0)right=min(right,limit);else left=min(left,limit);
                }
                double gain=0,loss=0;
                for(int dir:{-1,1}) {
                    double slope=dir==1?left:right;
                    double inner_slope=2.;
                    int end=0;
                    for(int delta=1;delta<=count/4;++delta) {
                        int target=(pos+dir*delta+count)%count;
                        if(sine[delta]==0 || low[target]<=0)continue;
                        double test=(radius/low[target]-cosine[delta])/sine[delta];
                        if(std::isfinite(test) && test<inner_slope){inner_slope=test;end=delta;}
                    }
                    for(int delta=dir<0;delta<count/4;++delta) {
                        int target=(pos+dir*delta+count)%count;
                        double supp=cosine[delta]-slope*sine[delta];
                        if(supp>0 && std::isfinite(supp) && high[target]>0)
                            loss+=max(0.,high[target]-radius/supp)*cost[target]/high[target];
                        double edge=cosine[delta]+inner_slope*sine[delta];
                        if(edge>0 && std::isfinite(edge) && delta<end && low[target]>0)
                            gain+=max(0.,radius/edge-low[target])*weight[target]/low[target];
                    }
                }
                double denominator=balance*gain+loss+1e-8;
                if(!std::isfinite(denominator) || denominator<=0)continue;
                double score=gain*loss/denominator;
                if(std::isfinite(score) && score>best) {
                    choice={rays[pos].horizontal*ratio/128,rays[pos].vertical*ratio/128};
                    best=score;
                }
            }
        }
        return choice;
    }
};
}
