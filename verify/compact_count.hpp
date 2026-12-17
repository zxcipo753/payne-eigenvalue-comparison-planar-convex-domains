#pragma once
#include "moment_bound.hpp"

namespace proof {
template<int size> struct Compact {
    double data[size][size]={};
    template<int sign,int pivots,int pos=0>
    int sweep(double magnitude) {
        double pivot=data[pos][pos];
        if(!pivot)pivot=sign*0x1p-120;
        double edge=0;
        for(int col=pos+1;col<size;++col)edge=max(edge,std::abs(data[pos][col]));
        double inverse=1/pivot;
        double change=std::abs(inverse)*edge*edge;
        assert(magnitude>=0 && magnitude<bound && std::abs(inverse)<bound && change<bound);
        double charge=sign*((magnitude+3*change)*((size-1-pos)*0x1p-52)+0x1p-280);
        for(int row=pos+1;row<size;++row) {
            double factor=inverse*data[pos][row];
            for(int col=row;col<size;++col)data[row][col]-=factor*data[pos][col];
            double diag=data[row][row]+charge;
            data[row][row]=sign>0?up(diag):down(diag);
        }
        if constexpr(pos+1==pivots)return pivot<0;
        else return (pivot<0)+sweep<sign,pivots,pos+1>((magnitude+change)*1.00001+0x1p-240);
    }
};
}
