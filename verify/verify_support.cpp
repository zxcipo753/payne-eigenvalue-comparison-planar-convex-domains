#include "contact_cover.hpp"
#include "higher_moments.hpp"
#include <iostream>

namespace proof {
struct Support {
    Cover geometry{24,3};
    Polygon directions=circle(96);
    vector<Bins> lists;
    Cuts base;
    Support() {
        Box cosine=Box(997858923238)/1000000000000LL;
        Box sine=Box(65403129200)/1000000000000LL;
        auto multiple=[](Box value,int steps) {
            for(int pos=0;pos<steps;++pos)value=2*value*value-1;
            return value;
        };
        Box upper=cosine+Box(1)/1000000000000LL;
        assert(multiple(cosine,4).high<.5 && multiple(upper,4).low>.5);
        for(int steps=0;steps<4;++steps)assert(multiple({cosine.low,upper.high},steps).low>0);
        cosine={cosine.low,upper.high};
        Box other=sine+Box(60)/1000000000000LL;
        assert((cosine*cosine+sine*sine).high<1 && (cosine*cosine+other*other).low>1);
        sine={sine.low,other.high};
        Box horizontal=1,vertical=0;
        for(int pos=0;pos<96;++pos) {
            auto point=directions[pos];
            Box error_h=horizontal*grid-point.horizontal,error_v=vertical*grid-point.vertical;
            assert(error_h.low>=-3 && error_h.high<=3 && error_v.low>=-3 && error_v.high<=3);
            Box next=horizontal*cosine-vertical*sine;
            vertical=vertical*cosine+horizontal*sine;
            horizontal=next;
        }
        constexpr Int cap=1154701;
        static_assert(3*cap*cap>4*grid*grid);
        for(int pos=0;pos<96;pos+=2) {
            Line line={directions[pos],cap};
            base.push_back(line);base.push_back(line);
        }
        Bins active;
        auto next=[&](auto &next,int pos)->void {
            if(!active.empty() && pos>active.back()+4)return;
            if(pos==24) {
                if(active.size()<6)return;
                int length=active.size();
                for(int index=0;index<length;++index) {
                    int prev=index==0?active.back()-24:active[index-1];
                    int after=index+1==length?active.front()+24:active[index+1];
                    if(active[index]-prev>4 || after-prev<=4)return;
                }
                lists.push_back(active);
                return;
            }
            if(pos>=4 && active.empty())return;
            next(next,pos+1);
            if(active.size()>=2 && pos-active[active.size()-2]<=4)return;
            active.push_back(pos);next(next,pos+1);active.pop_back();
        };
        next(next,0);
        assert(!lists.empty());
    }
    bool canonical(const Bins &bins) const {
        for(int sign:{-1,1})for(int shift:{0,12}) {
            Bins alternate;
            for(int pos:bins)alternate.push_back((sign*pos-(sign<0)+shift+24)%24);
            std::sort(alternate.begin(),alternate.end());
            if(alternate<bins)return false;
        }
        return true;
    }
    void append(Cuts &cuts,const Bins &bins,int offset) const {
        for(int pos:bins)for(int end:{0,4})cuts.push_back({directions[(4*pos+offset+end)%96],grid+12});
    }
    void run(int left,int right,int level,int index) const {
        int checked=0;
        Box start=Box(left)/1000,stop=Box(right)/1000,threshold=Box(level)/10000;
        auto pass=[&](const Cuts &cuts) {
            ++checked;
            auto shape=geometry.outline(cuts);
            for(int count:{64,128,256,512}) {
                Profile profile(shape,count,true);
                if(index>=6) {
                    if(higher_count<6>(profile.cells,profile.extent,start,stop,threshold,index)<index)return true;
                    continue;
                }
                auto test=index==2?half_count:four_count;
                if(test(profile.cells,profile.extent,start,stop,threshold,false,index,1)<index)return true;
            }
            return false;
        };
        vector<Cuts> pending;
        int initial=0;
        for(const auto &bins:lists)if(canonical(bins)) {
            ++initial;
            Cuts cuts=base;
            append(cuts,bins,0);
            if(!pass(cuts))pending.push_back(cuts);
        }
        assert(initial>0);
        std::cout<<"Support "<<index<<" "<<left<<" "<<right<<" roots "<<initial<<" of "<<lists.size()<<" open "<<pending.size()<<std::flush;
        for(int offset:{2,1,3}) {
            if(pending.empty())break;
            assert(pending.size()<=100);
            vector<Bins> needed;
            for(const auto &bins:lists) {
                Cuts cuts=base;
                append(cuts,bins,offset);
                if(!pass(cuts))needed.push_back(bins);
            }
            vector<Cuts> later;
            for(auto &cuts:pending)for(const auto &bins:needed) {
                auto combined=cuts;
                append(combined,bins,offset);
                if(!pass(combined))later.push_back(std::move(combined));
            }
            pending.swap(later);
            std::cout<<" shift "<<offset<<" lists "<<needed.size()<<" open "<<pending.size()<<std::flush;
        }
        std::cout<<" checks "<<checked<<std::endl;
        assert(pending.empty());
    }
};
}

int main() {
    proof::check_environment();
    proof::Support cover;
    int left,right,level,index,total=0;
    while(std::cin>>left>>right>>level>>index) {
        assert(1000<=left && left<right && right<=5000 && index>=2 && index<=10 && index%2==0);
        cover.run(left,right,level,index);
        ++total;
    }
    assert(total>0);
    std::cout<<"PASS "<<total<<" blocks"<<std::endl;
}
