from rational_lobes import lobes,row,save,OUT
import sys
if __name__=='__main__':
    Nlist=list(map(int,sys.argv[1:]))
    with (OUT/f'refine_{Nlist[0]}.jsonl').open('w') as fp:
        for N in Nlist:
            for c,b in [(.95,0.),(.95,.005),(.925,0.),(.9,0.),(.875,0.),(.85,0.)]:
                D,B=lobes(c,b,N,8)
                r=row('rational dumbbell',2,'rational conformal Ritz',dict(N=N,b=b,c=c),D,B,8)
                save(r,fp)
                print(N,b,c,*(round(x,9) for x in [D[2],B[1],B[1]/D[2],D[4],B[3],B[3]/D[4]]),flush=True)
