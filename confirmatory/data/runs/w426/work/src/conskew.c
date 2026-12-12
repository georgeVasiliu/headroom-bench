#include "lib.h"
/* tabu search over skew-symmetric-179-minus-one submanifold of length-178 space */
static int tabu[NN]; static int bestE; static const char*outfile;
static int del; /* deleted position in 0..178 (of the 179-length seq) */
static inline int mapx(int x){ return x<del? x : x-1; }
static inline int dEpair(int i,int j){ /* i<j in 178-space */
    int ai=a[i],aj=a[j],kd=j-i,s=0;
    for(int k=1;k<m;k++){
        int t=-2*ai*(ap[OFF+i-k]+ap[OFF+i+k])-2*aj*(ap[OFF+j-k]+ap[OFF+j+k]);
        if(k==kd)t+=4*ai*aj;
        int c=C[k]; s+=2*c*t+t*t;
    }
    return s;
}
static inline int dEsingle(int i){
    int ai=a[i],s=0;
    for(int k=1;k<m;k++){int t=-2*ai*(ap[OFF+i-k]+ap[OFF+i+k]);int c=C[k];s+=2*c*t+t*t;}
    return s;
}
static inline void flipPair(int i,int j){
    int ai=a[i],aj=a[j],kd=j-i;
    for(int k=1;k<m;k++) C[k]+= -2*ai*(ap[OFF+i-k]+ap[OFF+i+k])-2*aj*(ap[OFF+j-k]+ap[OFF+j+k]);
    C[kd]+=4*ai*aj; a[i]=-ai; a[j]=-aj;
}
static inline void flipSingle(int i){
    int ai=a[i];
    for(int k=1;k<m;k++) C[k]+= -2*ai*(ap[OFF+i-k]+ap[OFF+i+k]);
    a[i]=-ai;
}
int main(int argc,char**argv){
    double secs=argc>1?atof(argv[1]):5.0;
    if(argc>2)rs=strtoull(argv[2],0,10);
    int tenLo=argc>3?atoi(argv[3]):5,tenHi=argc>4?atoi(argv[4]):10;
    outfile=argc>5?argv[5]:"/work/ck.txt";
    const char*init=argc>6?argv[6]:"/work/sk1.txt";
    m=178;
    /* load 179-length skew sequence, choose best deletion */
    int s179[NN],cnt=0,c;
    FILE*f=fopen(init,"r");
    while((c=fgetc(f))!=EOF){ if(c=='+')s179[cnt++]=1; else if(c=='-')s179[cnt++]=-1; }
    fclose(f);
    int L=cnt; /* expect 179 */
    int bestDel=-1,bestDelE=INT_MAX;
    for(int p=0;p<L;p++){
        int tmp[NN],q=0; for(int i=0;i<L;i++) if(i!=p) tmp[q++]=s179[i];
        int ee=0;
        for(int k=1;k<q;k++){int cc=0;for(int i=0;i+k<q;i++)cc+=tmp[i]*tmp[i+k];ee+=cc*cc;}
        if(ee<bestDelE){bestDelE=ee;bestDel=p;}
    }
    del=bestDel;
    { int q=0; for(int i=0;i<L;i++) if(i!=del) a[q++]=s179[i]; }
    compute_all();
    bestE=E; save_seq(outfile,a,m);
    fprintf(stderr,"start E=%d del=%d\n",E,del);
    int bs[NN]; memcpy(bs,a,sizeof(int)*NN);
    memset(tabu,0,sizeof(tabu));
    clock_t t0=clock(); long long iters=0; int since=0;
    int half=89;
    while((double)(clock()-t0)/CLOCKS_PER_SEC<secs){
        int bd=INT_MAX,bi=-1;
        for(int p=0;p<=half;p++){
            int x1=p,x2=178-p;
            int i1 = (x1==del)? -1 : mapx(x1);
            int i2 = (x2==del)? -1 : mapx(x2);
            int d;
            if(i1<0&&i2<0) continue;
            if(i1>=0&&i2>=0){
                if(i1==i2){ d=dEsingle(i1); if(tabu[i1]>iters&&!(E+d<bestE))continue; }
                else { int ii=i1<i2?i1:i2, jj=i1<i2?i2:i1; d=dEpair(ii,jj);
                       if((tabu[ii]>iters||tabu[jj]>iters)&&!(E+d<bestE))continue; }
            } else { int ii=i1>=0?i1:i2; d=dEsingle(ii); if(tabu[ii]>iters&&!(E+d<bestE))continue; }
            if(d<bd){bd=d;bi=p;}
        }
        if(bi<0)bi=0;
        { int x1=bi,x2=178-bi;
          int i1=(x1==del)?-1:mapx(x1), i2=(x2==del)?-1:mapx(x2);
          if(i1>=0&&i2>=0){ if(i1==i2) flipSingle(i1); else { int ii=i1<i2?i1:i2,jj=i1<i2?i2:i1; flipPair(ii,jj);} }
          else { int ii=i1>=0?i1:i2; flipSingle(ii); }
        }
        E+=bd; iters++;
        tabu[bi]=(int)(iters+tenLo+(int)(rnd01()*(tenHi-tenLo+1)));
        if(E<bestE){bestE=E;memcpy(bs,a,sizeof(int)*NN);save_seq(outfile,a,m);since=0;
            fprintf(stderr,"%.1f %d\n",(double)(clock()-t0)/CLOCKS_PER_SEC,bestE);}
        else if(++since>30000){
            memcpy(a,bs,sizeof(int)*NN);
            for(int j=0;j<4;j++){int i=(int)(rnd01()*m);if(i>=m)i=m-1;a[i]=-a[i];}
            compute_all(); memset(tabu,0,sizeof(tabu)); since=0;
        }
    }
    fprintf(stderr,"CONSKEW iters=%lld bestE=%d\n",iters,bestE);
    return 0;
}
