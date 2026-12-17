#include "contact_cover.hpp"
#include "local_moments.hpp"
#include <iostream>

namespace proof {
struct ContactInterval {int low,high;};
using List=vector<ContactInterval>;

struct Angular {
    static constexpr int bins=20,step=32,period=bins*step,gap=period/5;
    Cover geometry{24,3};
    Polygon normals=circle(period);
    Cuts base;
    vector<List> roots;
    Angular() {
        constexpr Int unit=1000000000000LL,cap=1236069;
        Box cosine=Box(999951808959,999951808960)/unit;
        auto polynomial=[](Box start) {
            for(int turn=0;turn<6;++turn) {
                start=2*start*start-1;
                assert(start.low>0);
            }
            return 4*start*start-2*start-1;
        };
        assert(polynomial(cosine.low).high<0 && polynomial(cosine.high).low>0);
        Box sine=Box(9817319200,9817319500)/unit;
        assert((cosine*cosine+Box(sine.low)*sine.low).high<1);
        assert((cosine*cosine+Box(sine.high)*sine.high).low>1);
        Box hor=1,vert=0;
        for(int pos=0;pos<period/4;++pos) {
            Point point=normals[pos];
            Box err_h=hor*grid-point.horizontal,err_v=vert*grid-point.vertical;
            assert(err_h.low>=-4 && err_h.high<=4 && err_v.low>=-4 && err_v.high<=4);
            Box next=hor*cosine-vert*sine;
            vert=hor*sine+vert*cosine;hor=next;
        }
        static_assert((cap+grid)*(cap+grid)>5*grid*grid);
        static_assert(cap*cap*125<191*grid*grid);
        for(int pos=0;pos<period;pos+=10) {
            Line line={normals[pos],cap};
            base.push_back(line);base.push_back(line);
        }
        Bins chosen;
        auto generate=[&](auto &generate,int begin)->void {
            int size=chosen.size();
            if(size>=5 && chosen.front()+bins-chosen.back()<=4 && chosen.front()+bins-chosen[size-2]>=4 && chosen[1]+bins-chosen.back()>=4) {
                bool canonical=true;
                for(int sign:{-1,1})for(int shift:{0,bins/2}) {
                    Bins alternate;
                    for(int pos:chosen)alternate.push_back((pos*sign+shift-(sign<0)+bins)%bins);
                    std::sort(alternate.begin(),alternate.end());
                    if(alternate<chosen)canonical=false;
                }
                if(canonical) {
                    List arcs;
                    for(int pos:chosen)arcs.push_back({pos*step,(pos+1)*step});
                    roots.push_back(arcs);
                }
            }
            if(size==9)return;
            for(int pos=begin;pos<bins;++pos) {
                if((!size && pos>=4) || (size && pos>chosen.back()+4))break;
                if(size>=2 && pos-chosen[size-2]<4)continue;
                chosen.push_back(pos);generate(generate,pos);chosen.pop_back();
            }
        };
        generate(generate,0);
        assert(roots.size()==2642);
    }
    bool tighten(List &arcs) const {
        int size=arcs.size();
        bool progress=true;
        while(progress) {
            progress=false;
            auto bound=[&](int from,int to,int limit) {
                limit+=((from/size)-(to/size))*period;
                auto &prev=arcs[from%size],&next=arcs[to%size];
                if(next.high>prev.high+limit) {next.high=prev.high+limit;progress=true;}
                if(prev.low<next.low-limit) {prev.low=next.low-limit;progress=true;}
            };
            for(int pos=0;pos<size;++pos) {
                bound(pos,pos+1,gap);
                bound(pos+1,pos,0);
                bound(pos+2,pos,-gap);
                for(auto arc:arcs)if(arc.low>arc.high)return false;
            }
        }
        return true;
    }
    int leaves=0,depth=0,nodes=0,rejected=0;
    int count,order;
    Box start,stop,threshold;
    void visit(List arcs,int level) {
        ++nodes;
        depth=max(depth,level);
        if(!tighten(arcs)) {++rejected;return;}
        Cuts cuts=base;
        int choice=-1,size=arcs.size();
        double score=0;
        for(int pos=0;pos<size;++pos) {
            auto arc=arcs[pos];
            for(int edge:{arc.low,arc.high})cuts.push_back({normals[edge%period],grid+16});
            if(arc.high-arc.low<2)continue;
            int span=arcs[(pos+1)%size].low-arcs[(pos+size-1)%size].high+((pos==0 || pos==size-1)?period:0);
            double weight=(arc.high-arc.low)*(span+step)*(1.+std::abs(normals[(arc.high+arc.low)/2].vertical)/double(grid));
            if(weight>score) {score=weight;choice=pos;}
        }
        auto shape=geometry.outline(std::move(cuts));
        int cells=level<4?count:level<10?count*2:count*4;
        Profile profile(shape,cells,true);
        auto test=order==2?half_count:four_count;
        if(test(profile.cells,profile.extent,start,stop,threshold,false,order,1)<order) {++leaves;return;}
        if(level>=12) {
            Profile fine(shape,128,true);
            if(local_count<6>(fine.cells,fine.extent,start,stop,threshold,order)<order) {++leaves;return;}
        }
        if(choice<0 || nodes>150000) {
            std::cerr<<"unresolved "<<level<<" nodes "<<nodes<<" angles";
            for(auto arc:arcs)std::cerr<<" "<<arc.low<<":"<<arc.high;
            std::cerr<<std::endl;
            std::exit(2);
        }
        auto original=arcs[choice];
        int mid=(original.low+original.high)/2;
        arcs[choice].high=mid;visit(arcs,level+1);
        arcs[choice]={mid,original.high};visit(arcs,level+1);
    }
    void run(int left,int right,int cut,int index,int cells) {
        start=Box(left)/1000;stop=Box(right)/1000;threshold=Box(cut)/10000;
        leaves=0;depth=0;nodes=0;rejected=0;count=cells;order=index;
        assert(index==2 || index==4);
        assert(1000<=left && left<right && right<=7000 && cells>=32 && cells<=256);
        for(auto root:roots)visit(root,0);
        assert(nodes==2*(leaves+rejected)-int(roots.size()) && leaves>0);
        std::cout<<"PASS "<<left<<" "<<right<<" k "<<order<<" roots "<<roots.size()<<" leaves "<<leaves<<" rejected "<<rejected<<" depth "<<depth<<std::endl;
    }
};
}

int main() {
    proof::check_environment();
    proof::Angular test;
    int left,right,level,index,cells,total=0;
    while(std::cin>>left>>right>>level>>index>>cells) {
        test.run(left,right,level,index,cells);
        ++total;
    }
    assert(total>0);
    std::cout<<"BLOCKS "<<total<<std::endl;
}
