#pragma once
#include "moment_bound.hpp"

namespace proof {
template<int dimension>
struct Matrix {
    Box data[dimension][dimension]={};
    Box *operator[](int row) {return data[row];}
    const Box *operator[](int row) const {return data[row];}
    Matrix scale(Box factor) const {
        Matrix result;
        for(int row=0;row<dimension;++row)for(int col=0;col<dimension;++col)
            result[row][col]=data[row][col]*factor;
        return result;
    }
    Matrix reduce(Box factor) const {
        Matrix result=*this;
        for(int pos=0;pos<dimension;++pos) {
            Box divisor=2*pos+1+factor*result[pos][pos];
            assert(divisor.low>0);
            Box weight=factor/divisor;
            array<Box,dimension> column;
            for(int row=pos%2;row<dimension;row+=2)column[row]=result[row][pos];
            for(int row=pos%2;row<dimension;row+=2)for(int col=row;col<dimension;col+=2)
                result[row][col]=result[col][row]=result[row][col]-weight*column[row]*column[col];
        }
        return result;
    }
    Matrix conjugate(const Matrix &change) const {
        Matrix work,result;
        for(int row=0;row<dimension;++row)for(int pos=row%2;pos<dimension;pos+=2)
            for(int col=0;col<=pos;++col)work[row][col]=work[row][col]+data[row][pos]*change[pos][col];
        for(int row=0;row<dimension;++row)for(int col=row;col<dimension;++col)
            for(int pos=row;pos<dimension;++pos)result[row][col]=result[row][col]+change[pos][row]*work[pos][col];
        return result;
    }
};

template<int dimension>
struct Transverse {
    static constexpr int limit=dimension==6?96:144;
    using Table=Matrix<dimension>;
    vector<Table> values[2];
    Transverse() {
        static_assert(dimension==6 || dimension==8);
        for(int offset:{1,2}) {
            int coeff[dimension][dimension]={};
            for(int row=0;row<dimension;++row)for(int col=row%2;col<=row;col+=2) {
                if(offset==1)coeff[row][col]=2*col+1;
                else for(int pos=col+1;pos<=row+1;pos+=2)coeff[row][col]+=(2*pos+1)*(2*col+1);
            }
            for(int slot=0;slot<=limit*16;++slot) {
                Box param=Box(slot)*.0625;
                Table result;
                for(int index=0;index<dimension;++index) {
                    int degree=offset+index;
                    Box edge=param/(2*degree+3);
                    Box diag=index+2>=dimension?eliminate_tail(param,offset,degree):
                        (3-offset)*(2*degree+1)-param/(2*degree-1)-edge;
                    for(int row=index%2;row<=index;row+=2)for(int col=index%2;col<=index;col+=2) {
                        result[row][col]=result[row][col]+diag*coeff[index][row]*coeff[index][col];
                        if(index<2)continue;
                        Box term=param/(2*degree-1)*coeff[index][row]*coeff[index-2][col];
                        result[row][col]=result[row][col]+term;
                        result[col][row]=result[col][row]+term;
                    }
                }
                values[offset-1].push_back(result);
            }
        }
    }
    Table get(Box parameter,int index) const {
        double level=parameter.high*16;
        assert(0<=level && level<limit*16);
        int slot=int(level);
        Box relative=Box(level)-slot;
        Table result;
        const auto &first=values[index][slot],&last=values[index][slot+1];
        for(int row=0;row<dimension;++row)for(int col=row;col<dimension;col+=2)
            result[row][col]=result[col][row]=first[row][col]*(1-relative)+last[row][col]*relative;
        return result;
    }
};

template<int dimension>
int higher_count(const vector<Cell> &cells,Int extent,Box left,Box right,Box level,int stop) {
    static const Transverse<dimension> table;
    using Table=Matrix<dimension>;
    constexpr int block=2*dimension;
    Box length=right*extent/grid;
    Box step=length*2/double(cells.size());
    Box change=right*right/(left*left)-1;
    Box extra=level-Box(197392)/10000/(length*length);
    Form<block> previous;
    bool first=true;
    int negative=0;
    for(auto cell:cells) {
        assert(cell.lower<cell.upper && cell.lower>=-2*grid && cell.upper<=2*grid);
        Box center=Box(cell.lower+cell.upper)/(2*grid);
        Box half=Box(max(Int(600000),cell.upper-cell.lower))/(2*grid);
        Box scale=1/half,shift=-center*scale;
        Table transform,principal;
        transform[0][0]=1;
        for(int row=0;row<dimension;++row) {
            principal[row][row]=2*row+1;
            if(row==0)continue;
            for(int col=0;col<=row;++col) {
                Box term=shift*transform[row-1][col];
                if(col)term=term+scale*transform[row-1][col-1];
                term=term*(2*row-1);
                if(row>=2)term=term-(row-1)*transform[row-2][col];
                transform[row][col]=term/row;
            }
        }
        Box ratio=step*step/(half*half);
        Box extra_cell=extra-Box(49348)/10000/(half*half);
        Box penalty=max(0.,(change*Box(max(0.,extra_cell.high))).high);
        if(((level+penalty)*half*half).high>=table.limit || ratio.high>.25)return stop;
        Table coeff=table.get((level+penalty)*half*half,0).reduce(ratio/28);
        Table value=table.get(level*half*half,1).reduce(ratio*ratio/90);
        Table widths[3]={principal.conjugate(transform).scale(scale),
                         coeff.conjugate(transform).scale(scale*ratio/30),
                         value.conjugate(transform).scale(scale*ratio*ratio/420)};
        Form<2*block> matrix;
        for(int row=first?2:0;row<4;++row)for(int col=row;col<4;++col)
            for(int horiz=0;horiz<dimension;++horiz)for(int vert=horiz;vert<dimension;++vert) {
                Box entry=widths[0][horiz][vert]*bending[row][col]+widths[1][horiz][vert]*gradient[row][col]+widths[2][horiz][vert]*mass[row][col];
                matrix.add(row*dimension+horiz,col*dimension+vert,entry,-1);
                if(horiz!=vert && row!=col)matrix.add(row*dimension+vert,col*dimension+horiz,entry,-1);
            }
        if(!first) {
            for(int row=0;row<block;++row)for(int col=row;col<block;++col)
                matrix.add(row,col,previous.value[row][col],-1);
            negative+=matrix.template eliminate<-1>(0,block,2*block);
            if(negative>=stop)return stop;
        }
        for(int row=0;row<block;++row)for(int col=row;col<block;++col)previous.value[row][col]=matrix.value[row+block][col+block];
        first=false;
    }
    return negative;
}
}
