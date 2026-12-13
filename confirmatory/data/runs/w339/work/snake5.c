#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>

static int X,Y,Z,N;
static int (*adj)[6];
static int *p,*pos,*nb,*bestp,*tmp;
static int m,C,bestm;
static double LAM,T,T0,T1;
static struct timespec t0;
static double tlimit;
static unsigned long long rs=88172645463325252ULL;
static int lastmove=-1;
static const char *outfile="/work/best.txt";
static inline unsigned long long rnd64(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline int rnd(int n){ return (int)(rnd64()%(unsigned long long)n); }
static inline double rndd(void){ return (double)(rnd64()>>11)/9007199254740992.0; }
static double now(void){ struct timespec t; clock_gettime(CLOCK_MONOTONIC,&t);
  return (t.tv_sec-t0.tv_sec)+1e-9*(t.tv_nsec-t0.tv_nsec); }
static int V(int x,int y,int z){ return (x*Y+y)*Z+z; }

static void save(void){
    FILE *f=fopen(outfile,"w"); if(!f) return;
    for(int i=0;i<bestm;i++){ int v=bestp[i]; fprintf(f,"%d %d %d\n",v/(Y*Z),(v/Z)%Y,v%Z); }
    fclose(f);
}
static void record(void){ if(C==0 && m>bestm){ bestm=m; memcpy(bestp,p,sizeof(int)*m); save(); } }

static inline void push_tail(int v){ p[m]=v; pos[v]=m; m++; for(int i=0;i<6;i++) nb[adj[v][i]]++; }
static inline void push_head(int v){ memmove(p+1,p,sizeof(int)*m); for(int i=0;i<m;i++) pos[p[i]]=i+1; m++;
    p[0]=v; pos[v]=0; for(int i=0;i<6;i++) nb[adj[v][i]]++; }
static inline void pop_tail(void){ int v=p[m-1]; m--; pos[v]=-1; for(int i=0;i<6;i++) nb[adj[v][i]]--; }
static inline void pop_head(void){ int v=p[0]; m--; for(int i=0;i<m;i++) pos[p[i]]=i;
    pos[v]=-1; for(int i=0;i<6;i++) nb[adj[v][i]]--; }

int main(int argc,char**argv){
    X=atoi(argv[1]);Y=atoi(argv[2]);Z=atoi(argv[3]);
    tlimit=argc>4?atof(argv[4]):10.0;
    LAM=argc>5?atof(argv[5]):2.0;
    T0=argc>6?atof(argv[6]):1.0;
    T1=argc>7?atof(argv[7]):0.05;
    if(argc>8) rs=strtoull(argv[8],0,10)*2654435761ULL+12345;
    if(argc>9) outfile=argv[9];
    N=X*Y*Z;
    adj=malloc(sizeof(int)*6*N); p=malloc(sizeof(int)*(N+2)); bestp=malloc(sizeof(int)*(N+2));
    tmp=malloc(sizeof(int)*(N+2)); pos=malloc(sizeof(int)*N); nb=calloc(N,sizeof(int));
    clock_gettime(CLOCK_MONOTONIC,&t0);
    for(int x=0;x<X;x++)for(int y=0;y<Y;y++)for(int z=0;z<Z;z++){
        int v=V(x,y,z),k=0,c[3]={x,y,z},dim[3]={X,Y,Z};
        for(int d=0;d<3;d++){ int w[3]={x,y,z};
            w[d]=(c[d]+1)%dim[d]; adj[v][k++]=V(w[0],w[1],w[2]);
            w[d]=(c[d]-1+dim[d])%dim[d]; adj[v][k++]=V(w[0],w[1],w[2]); }
    }
    for(int i=0;i<N;i++) pos[i]=-1;
    bestm=0;
    double tstart=now();
    double phase=(tlimit-tstart)/5.0;
    // restarts
    while(now()<tlimit){
        // init: random vertex, greedy random growth
        for(int i=0;i<N;i++){ pos[i]=-1; nb[i]=0; }
        m=0;C=0;
        int s=rnd(N); push_tail(s);
        long steps=0;
        double tt=tstart+ (tlimit-tstart)*0.0;
        (void)tt;
        // anneal
        double span=phase;
        double tbeg=now();
        double tend=tbeg+span; if(tend>tlimit) tend=tlimit; span=tend-tbeg;
        if(span<=0) break;
        while(1){
            steps++;
            if((steps&255)==0){ double el=now(); if(el>tend) break;
                double fr=(el-tbeg)/span; if(fr>1) fr=1;
                T=T0*pow(T1/T0,fr); }
            if((steps&1023)==0){ int cnt=0; for(int i=0;i<N;i++) if(pos[i]>=0) cnt++;
              if(cnt!=m){fprintf(stderr,"POSCOUNT step %ld cnt=%d m=%d lastmove=%d\n",steps,cnt,m,lastmove); return 1;}
              for(int i=0;i+1<m;i++){ int ok=0; for(int q=0;q<6;q++) if(adj[p[i]][q]==p[i+1]) ok=1; if(!ok){fprintf(stderr,"BADEDGE step %ld i=%d lastmove=%d m=%d\n",steps,i,lastmove,m); return 1;} }
              if(1){ int cc=0; static int seen[600];
              memset(seen,0,sizeof(seen));
              for(int i=0;i<m;i++){ if(seen[p[i]]){fprintf(stderr,"DUP at step %ld i=%d\n",steps,i); return 1;} seen[p[i]]=1;
                for(int q=0;q<6;q++){ int w=adj[p[i]][q]; if(pos[w]>=0 && abs(pos[w]-i)>1) cc++; } }
              if(cc!=C){ fprintf(stderr,"CMISMATCH step %ld C=%d real=%d m=%d\n",steps,C,cc,m); return 1; } }
            int r=rnd(1000); lastmove=r;
            int dE=0;
            if(r<400){ // grow
                int at=rnd(2);
                int e = at? p[m-1] : p[0];
                int cand[6],nc=0;
                for(int i=0;i<6;i++){ int w=adj[e][i]; if(pos[w]<0) cand[nc++]=w; }
                if(nc==0) continue;
                // weighted: prefer fewer path neighbours
                int bestv=-1,bw=0;
                for(int i=0;i<nc;i++){ int w=cand[i]; int wt=7-nb[w]; if(wt<1)wt=1; bw+=wt; }
                int pick=rnd(bw),acc=0,pv=cand[0];
                for(int i=0;i<nc;i++){ int w=cand[i]; int wt=7-nb[w]; if(wt<1)wt=1; acc+=wt; if(pick<acc){pv=w;break;} }
                bestv=pv;
                int cb=nb[bestv];
                dE = 1 - (int)(LAM*(cb-1)*2);  // scaled by 2 for integer-ish; use double below
                double de = 1.0 - LAM*(cb-1);
                if(de>=0 || rndd()<exp(de/T)){
                    if(at) push_tail(bestv); else push_head(bestv);
                    C += cb-1;
                    record();
                }
                (void)dE;
            } else if(r<720){ // backbite
                int at=rnd(2);
                int e = at? p[m-1] : p[0];
                int cand[8],nc=0;
                for(int i=0;i<6;i++){ int w=adj[e][i]; int j=pos[w]; if(j>=0 && j<m-1 && j>0) cand[nc++]=j; }
                if(nc==0) continue;
                int j=cand[rnd(nc)];
                if(at){ // reverse p[j+1..m-1]
                    for(int a=j+1,b=m-1;a<b;a++,b--){ int t=p[a];p[a]=p[b];p[b]=t; }
                    for(int i=j+1;i<m;i++) pos[p[i]]=i;
                } else { // reverse p[0..j-1]
                    for(int a=0,b=j-1;a<b;a++,b--){ int t=p[a];p[a]=p[b];p[b]=t; }
                    for(int i=0;i<j;i++) pos[p[i]]=i;
                }
                // C unchanged
            } else { // shrink
                if(m<=1) continue;
                int at=rnd(2);
                int e = at? p[m-1] : p[0];
                double de = -1.0 + LAM*(nb[e]-1);
                if(de>=0 || rndd()<exp(de/T)){
                    C -= (nb[e]-1);
                    if(at) pop_tail(); else pop_head();
                }
            }
        }
        fprintf(stderr,"phase end m=%d C=%d best=%d steps=%ld T=%g\n",m,C,bestm,steps,T);
        if(bestm>=N) break;
    }
    save();
    fprintf(stderr,"best=%d lam=%g\n",bestm,LAM);
    printf("%d\n",bestm);
    return 0;
}
