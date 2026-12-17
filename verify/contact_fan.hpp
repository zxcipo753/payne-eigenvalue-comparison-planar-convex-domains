#pragma once
#include "contact_cover.hpp"
#include <map>

namespace proof {
using Triple=array<int,3>;
struct Fan {
    static constexpr int degree=5,side=degree-1,inner=side*(side-1)/2;
    static constexpr int block=inner+2*side+1,size=block+side;
    Int local[block][block][4]={};
    Fan() {
        vector<Triple> terms;
        for(int first=1;first<degree;++first)for(int second=1;first+second<degree;++second)
            terms.push_back({first,second,degree-first-second});
        for(int pos=1;pos<=side;++pos)terms.push_back({pos,0,degree-pos});
        for(int pos=1;pos<=side;++pos)terms.push_back({0,pos,degree-pos});
        terms.push_back({0,0,degree});
        assert(terms.size()==block);
        auto integral=[](Triple test,Triple trial){
            Int value=1;
            for(int coord=0;coord<3;++coord)
                for(int pos=2;pos<=test[coord]+trial[coord];++pos)value*=pos;
            return value;
        };
        for(int row=0;row<block;++row)for(int col=row;col<block;++col) {
            auto &out=local[row][col];
            out[3]=integral(terms[row],terms[col]);
            for(int first:{0,1})for(int second:{0,1})for(int coord:{first,2})for(int other:{second,2}) {
                Triple test=terms[row],trial=terms[col];
                int sign=(coord==2)==(other==2)?1:-1;
                int mult=test[coord]-- * trial[other]-- * sign;
                if(mult)out[first+second]+=mult*integral(test,trial)*(2*degree+1)*(2*degree+2);
            }
            for(auto entry:out)assert(std::abs(entry)<(Int(1)<<52));
        }
    }
    template<class Scalar>
    struct Tri {
        Scalar first,mixed,last,area;
        Tri(Point left,Point right,Scalar inverse) {
            Int det=left.cross(right);
            assert(det>0 && left.square()<=4*grid*grid && right.square()<=4*grid*grid);
            first=(right.horizontal*right.horizontal+inverse*(right.vertical*right.vertical))/det;
            mixed=-(right.horizontal*left.horizontal+inverse*(right.vertical*left.vertical))/det;
            last=(left.horizontal*left.horizontal+inverse*(left.vertical*left.vertical))/det;
            area=Scalar(det)/(grid*grid);
        }
    };
    template<class Scalar>
    vector<Tri<Scalar>> sectors(const Polygon &shape,Scalar aspect) const {
        vector<Tri<Scalar>> result;
        result.reserve(shape.size());
        Point prev=shape.back();
        Scalar inverse=1/(aspect*aspect);
        for(auto point:shape) {result.emplace_back(prev,point,inverse);prev=point;}
        return result;
    }
    template<class Scalar>
    int count(const vector<Tri<Scalar>> &parts,Scalar level) const {
        constexpr bool rigorous=std::is_same_v<Scalar,Box>;
        Form<2*side+1> trace;
        int negative=0;
        for(int pos=0;pos<int(parts.size());++pos) {
            const auto &part=parts[pos];
            bool first=pos==0,final=pos+1==int(parts.size());
            Form<size> matrix;
            int stop=first || final?block:size;
            int limit=first?inner:final?stop:inner+side;
            auto add=[&](int row,int col,Scalar term) {
                if constexpr(rigorous)matrix.add(row,col,term,1);
                else matrix.value[min(row,col)][max(row,col)]+=term;
            };
            Scalar scaled=level*part.area;
            for(int row=0;row<block;++row)for(int col=row;col<block;++col) {
                const auto &entry=local[row][col];
                Scalar term=part.first*entry[0]+part.mixed*entry[1]+part.last*entry[2]-scaled*entry[3];
                add(row==block-1?stop-1:row,col==block-1?stop-1:col,term);
            }
            if(!first) {
                auto address=[&](int index){return inner+index+(index>=side && !final?side:0);};
                for(int row=0;row<=2*side;++row)for(int col=row;col<=2*side;++col)
                    add(address(row),address(col),trace.value[row][col]);
            }
            if constexpr(rigorous)negative+=matrix.template eliminate<1>(0,limit,stop);
            else {
                for(int pivot=0;pivot<limit;++pivot) {
                    double value=matrix.value[pivot][pivot];
                    if(!std::isfinite(value) || value==0)return -1;
                    if(value<0)++negative;
                    for(int row=pivot+1;row<stop;++row) {
                        double factor=matrix.value[pivot][row]/value;
                        if(!std::isfinite(factor))return -1;
                        for(int col=row;col<stop;++col) {
                            matrix.value[row][col]-=factor*matrix.value[pivot][col];
                            if(!std::isfinite(matrix.value[row][col]))return -1;
                        }
                    }
                }
            }
            if(!final) {
                auto address=[&](int index){
                    if(index==2*side)return stop-1;
                    return first && index>=side?inner+index-side:inner+side+index;
                };
                for(int row=0;row<=2*side;++row)for(int col=row;col<=2*side;++col) {
                    int left=address(row),right=address(col);
                    trace.value[row][col]=matrix.value[min(left,right)][max(left,right)];
                }
            }
        }
        return negative;
    }
    int upper(const Polygon &shape,int left,int previous,int index) const {
        if(left<=0)return previous;
        auto trial=sectors(shape,left/1000.);
        int low=0,high=previous;
        while(high>low+1) {
            int mid=(low+high)/2;
            int estimate=count(trial,mid/10000.);
            if(estimate<0)return previous;
            if(estimate>index)high=mid;else low=mid;
        }
        if(high>=previous)return previous;
        auto exact=sectors(shape,Box(left)/1000);
        for(int slack:{0,1,5,25,100,500,2000}) {
            int level=high+slack;
            if(level>=previous)break;
            if(count(exact,Box(level)/10000)>index)return level;
        }
        return previous;
    }
};
}
