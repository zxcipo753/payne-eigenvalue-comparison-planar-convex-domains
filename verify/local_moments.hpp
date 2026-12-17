#pragma once
#include "higher_moments.hpp"

namespace proof {
template<int dimension>
Matrix<dimension> basis_change(Box shift,Box stretch) {
    Matrix<dimension> result;
    result[0][0]=1;
    for(int row=0;row+1<dimension;++row) {
        for(int col=0;col<=row;++col) {
            Box value=result[row][col]*(2*row+1)/(row+1);
            result[row+1][col]=result[row+1][col]+value*shift;
            Box edge=value*stretch/(2*col+1);
            result[row+1][col+1]=result[row+1][col+1]+edge*(col+1);
            if(col)result[row+1][col-1]=result[row+1][col-1]+edge*col;
            if(row>col)result[row+1][col]=result[row+1][col]-result[row-1][col]*row/(row+1);
        }
    }
    return result;
}

template<int dimension>
void transfer(Form<4*dimension> &matrix,const Form<2*dimension> &previous,const Matrix<dimension> &change) {
    constexpr int block=2*dimension;
    Box work[block][block]={};
    for(int row=0;row<block;++row)for(int col=0;col<block;++col) {
        for(int pos=col;pos<(col/dimension+1)*dimension;++pos)
            work[row][col]=work[row][col]+previous.value[min(row,pos)][max(row,pos)]*change[pos%dimension][col%dimension];
    }
    for(int row=0;row<block;++row)for(int col=row;col<block;++col) {
        Box result=0;
        for(int pos=row;pos<(row/dimension+1)*dimension;++pos)
            result=result+change[pos%dimension][row%dimension]*work[pos][col];
        matrix.add(row,col,result,-1);
    }
}

template<int dimension>
int local_count(const vector<Cell> &cells,Int extent,Box left,Box right,Box level,int stop) {
    static const Transverse<dimension> table;
    using Table=Matrix<dimension>;
    constexpr int block=2*dimension;
    Box length=right*extent/grid;
    Box step=length*2/double(cells.size());
    Box change=right*right/(left*left)-1;
    Box extra=level-Box(197392)/10000/(length*length);
    Form<block> previous;
    Int last_center=0,last_width=0;
    int negative=0;
    for(auto cell:cells) {
        assert(cell.lower<cell.upper && cell.lower>=-2*grid && cell.upper<=2*grid);
        Int center=cell.lower+cell.upper,width=max(Int(400000),cell.upper-cell.lower);
        Box half=Box(width)/(2*grid);
        Box ratio=step*step/(half*half);
        Box extra_cell=extra-Box(49348)/10000/(half*half);
        Box penalty=max(0.,(change*Box(max(0.,extra_cell.high))).high);
        if(((level+penalty)*half*half).high>=table.limit || ratio.high>.4)return stop;
        Table coeff=table.get((level+penalty)*half*half,0).reduce(ratio/28).scale(ratio/30);
        Table value=table.get(level*half*half,1).reduce(ratio*ratio/90).scale(ratio*ratio/420);
        Form<2*block> matrix;
        for(int row=last_width?0:2;row<4;++row)for(int col=row;col<4;++col)
            for(int horiz=0;horiz<dimension;++horiz)for(int vert=horiz;vert<dimension;vert+=2) {
                int bend=(horiz==vert?(2*horiz+1)*bending[row][col]:0);
                Box entry=(bend+coeff[horiz][vert]*gradient[row][col]+value[horiz][vert]*mass[row][col])/half;
                matrix.add(row*dimension+horiz,col*dimension+vert,entry,-1);
                if(horiz!=vert && row!=col)matrix.add(row*dimension+vert,col*dimension+horiz,entry,-1);
            }
        if(last_width) {
            auto transition=basis_change<dimension>(Box(center-last_center)/last_width,Box(width)/last_width);
            transfer(matrix,previous,transition);
            negative+=matrix.template eliminate<-1>(0,block,2*block);
            if(negative>=stop)return stop;
        }
        for(int row=0;row<block;++row)for(int col=row;col<block;++col)previous.value[row][col]=matrix.value[row+block][col+block];
        last_width=width;last_center=center;
    }
    return negative;
}
}
