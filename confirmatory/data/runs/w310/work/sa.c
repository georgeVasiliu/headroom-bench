#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>

#define N 20

static unsigned char L[N][N];
static int M[N][N];
static long total;
static unsigned long long rs = 88172645463325252ULL;
static inline unsigned long long rnd(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline int rndint(int n){ return (int)(rnd()%(unsigned)n); }
static inline double rndd(void){ return (double)(rnd()>>11)*(1.0/9007199254740992.0); }

static int paircontrib(int r1,int r2){
    int pos[N];
    for(int c=0;c<N;c++) pos[L[r1][c]]=c;
    int m=0;
    for(int c=0;c<N;c++){
        int p=pos[L[r2][c]];
        if(p>c && pos[L[r2][p]]==c) m++;
    }
    return m;
}
static long fullcount(void){
    long t=0;
    for(int a=0;a<N;a++)for(int b=a+1;b<N;b++){ M[a][b]=paircontrib(a,b); t+=M[a][b]; }
    return t;
}

static void print_square(FILE*f){
    for(int r=0;r<N;r++){
        for(int c=0;c<N;c++){ if(c) fputc(' ',f); fprintf(f,"%d",L[r][c]); }
        fputc('\n',f);
    }
}
static void save(const char*path,long val){
    FILE*f=fopen(path,"w"); if(!f) return;
    print_square(f); fclose(f);
}

/* build the structured family seed: 16 random latin squares of order 5 */
static void build_family(void){
    int P[4][4][5],Q[4][4][5];
    for(int a=0;a<4;a++)for(int b=0;b<4;b++){
        int *p=P[a][b],*q=Q[a][b];
        for(int i=0;i<5;i++){p[i]=i;q[i]=i;}
        for(int i=4;i>0;i--){int j=rndint(i+1);int t=p[i];p[i]=p[j];p[j]=t;}
        for(int i=4;i>0;i--){int j=rndint(i+1);int t=q[i];q[i]=q[j];q[j]=t;}
    }
    for(int a=0;a<4;a++)for(int i=0;i<5;i++)for(int b=0;b<4;b++)for(int j=0;j<5;j++){
        int s=5*(a^b)+((P[a][b][i]+Q[a][b][j])%5);
        L[a*5+i][b*5+j]=(unsigned char)s;
    }
}
static void build_group(void){ /* Z_2^2 x Z_5 */
    for(int a=0;a<4;a++)for(int i=0;i<5;i++)for(int b=0;b<4;b++)for(int j=0;j<5;j++)
        L[a*5+i][b*5+j]=(unsigned char)(5*(a^b)+((i+j)%5));
}
static void build_cyclic(void){
    for(int r=0;r<N;r++)for(int c=0;c<N;c++)L[r][c]=(unsigned char)((r+c)%N);
}
static void build_random(void){
    build_cyclic();
    /* random walk with row cycle moves to randomize */
    for(int it=0;it<4000;it++){
        int r1=rndint(N),r2=rndint(N); if(r1==r2) continue;
        int pos[N]; for(int c=0;c<N;c++) pos[L[r1][c]]=c;
        int pi[N]; for(int c=0;c<N;c++) pi[c]=pos[L[r2][c]];
        int seen[N]; memset(seen,0,sizeof(seen));
        int cyc[N][N],cl[N],nc=0;
        for(int c=0;c<N;c++) if(!seen[c]){
            int len=0,x=c; while(!seen[x]){seen[x]=1;cyc[nc][len++]=x;x=pi[x];}
            cl[nc]=len; nc++;
        }
        int idx=rndint(nc);
        if(cl[idx]<3) continue;
        for(int t=0;t<cl[idx];t++){int c=cyc[idx][t];unsigned char tmp=L[r1][c];L[r1][c]=L[r2][c];L[r2][c]=tmp;}
    }
}


static int valid(void){ for(int r=0;r<N;r++){int s[N]={0};for(int c=0;c<N;c++){if(L[r][c]>=N||s[L[r][c]]++)return 0;}}
  for(int c=0;c<N;c++){int s[N]={0};for(int r=0;r<N;r++){if(s[L[r][c]]++)return 0;}} return 1;}
static void perturb(int k){
    for(int it=0;it<k;it++){
        int r1=rndint(N),r2=rndint(N); if(r1==r2) continue;
        int pos[N]; for(int c=0;c<N;c++) pos[L[r1][c]]=c;
        int pi[N]; for(int c=0;c<N;c++) pi[c]=pos[L[r2][c]];
        int seen[N]; memset(seen,0,sizeof(seen));
        int cyc[N][N],cl[N],nc=0;
        for(int c=0;c<N;c++) if(!seen[c]){
            int len=0,x=c; while(!seen[x]){seen[x]=1;cyc[nc][len++]=x;x=pi[x];}
            cl[nc]=len; nc++;
        }
        int idx=rndint(nc);
        if(cl[idx]<3) continue;
        for(int t=0;t<cl[idx];t++){int c=cyc[idx][t];unsigned char tmp=L[r1][c];L[r1][c]=L[r2][c];L[r2][c]=tmp;}
    }
}
static int build_load(void){
    FILE*f=fopen("/work/solution.txt","r"); if(!f) return 0;
    for(int r=0;r<N;r++)for(int c=0;c<N;c++){ int v; if(fscanf(f,"%d",&v)!=1){fclose(f);return 0;} if(v<0||v>=N){fclose(f);return 0;} L[r][c]=(unsigned char)v; }
    fclose(f);
    if(!valid()) return 0;
    return 1;
}

static void isotopy(void){
    /* random row perm, col perm, symbol perm - keeps intercalate count */
    int pr[N],pc[N],ps[N],tmp[N];
    for(int i=0;i<N;i++){pr[i]=i;pc[i]=i;ps[i]=i;}
    for(int i=N-1;i>0;i--){int j=rndint(i+1);int t=pr[i];pr[i]=pr[j];pr[j]=t;}
    for(int i=N-1;i>0;i--){int j=rndint(i+1);int t=pc[i];pc[i]=pc[j];pc[j]=t;}
    for(int i=N-1;i>0;i--){int j=rndint(i+1);int t=ps[i];ps[i]=ps[j];ps[j]=t;}
    unsigned char T[N][N];
    for(int r=0;r<N;r++)for(int c=0;c<N;c++) T[pr[r]][pc[c]]=L[r][c];
    for(int r=0;r<N;r++)for(int c=0;c<N;c++) L[r][c]=(unsigned char)ps[T[r][c]];
}

int main(int argc,char**argv){
    long seed = argc>1? atol(argv[1]) : 1;
    double seconds = argc>2? atof(argv[2]) : 60.0;
    int mode = argc>3? atoi(argv[3]) : 0;
    rs = 88172645463325252ULL ^ (unsigned long long)(seed*2654435761u+12345);
    for(int i=0;i<50;i++) rnd();

    long best=-1;
    if(build_load()) best=fullcount();
    clock_t t0=clock();
    int round=0;
    while(1){
        double el=(double)(clock()-t0)/CLOCKS_PER_SEC;
        if(el>seconds) break;
        /* choose seed type */
        int st = (round==0? mode : (int)(rnd()%5));
        if(st==0) build_random();
        else if(st==1) build_family();
        else if(st==2) build_group();
        else if(st==4){ if(!build_load()) build_family(); else perturb(400); }
        else build_cyclic();
        if(st!=2 && st!=3 && st!=1) {}
        total=fullcount();
        if(total>best){best=total; save("/work/solution.txt",best); fprintf(stderr,"round %d seedtype %d init %ld best %ld\n",round,st,total,best);}
        /* anneal */
        double T0 = 3.5, T1 = 0.03;
        int steps = 150000 + (int)(rnd()%250000);
        for(int it=0; it<steps; it++){
            if((it&1023)==0){
                double el2=(double)(clock()-t0)/CLOCKS_PER_SEC;
                if(el2>seconds) break;
            }
            double T = T0*pow(T1/T0,(double)it/steps);
            if((rnd()%20000)==0){ isotopy(); total=fullcount(); } /* rare isotopy */
            int r1=rndint(N),r2=rndint(N);
            if(r1==r2) continue;
            int pos[N]; for(int c=0;c<N;c++) pos[L[r1][c]]=c;
            int pi[N]; for(int c=0;c<N;c++) pi[c]=pos[L[r2][c]];
            int seen[N]; memset(seen,0,sizeof(seen));
            int cyc[N][N],cl[N],nc=0;
            for(int c=0;c<N;c++) if(!seen[c]){
                int len=0,x=c; while(!seen[x]){seen[x]=1;cyc[nc][len++]=x;x=pi[x];}
                cl[nc]=len; nc++;
            }
            /* choose a cycle of length>=3, sometimes union of two */
            int idxs[64],nidx=0;
            for(int i=0;i<nc;i++) if(cl[i]>=3) idxs[nidx++]=i;
            if(nidx==0) continue;
            int ci=idxs[rndint(nidx)];
            int cols[N],ncol=0;
            for(int t=0;t<cl[ci];t++) cols[ncol++]=cyc[ci][t];
            if(nidx>1 && (rnd()%4)==0){
                int ci2=idxs[rndint(nidx)];
                if(ci2!=ci) for(int t=0;t<cl[ci2];t++) cols[ncol++]=cyc[ci2][t];
            }
            for(int t=0;t<ncol;t++){int c=cols[t];unsigned char tmp=L[r1][c];L[r1][c]=L[r2][c];L[r2][c]=tmp;}
            long delta=0;
            for(int x=0;x<N;x++){
                if(x==r1||x==r2) continue;
                int a=r1<x?r1:x, b=r1<x?x:r1;
                int nv=paircontrib(a,b); delta += nv-M[a][b];
                int a2=r2<x?r2:x, b2=r2<x?x:r2;
                int nv2=paircontrib(a2,b2); delta += nv2-M[a2][b2];
            }
            int acc = (delta>=0);
            if(!acc){ if(rndd() < exp((double)delta/T)) acc=1; }
            if(acc){
                for(int x=0;x<N;x++){
                    if(x==r1||x==r2) continue;
                    int a=r1<x?r1:x,b=r1<x?x:r1; M[a][b]=paircontrib(a,b);
                    int a2=r2<x?r2:x,b2=r2<x?x:r2; M[a2][b2]=paircontrib(a2,b2);
                }
                total+=delta;
                if(total>best){best=total; save("/work/solution.txt",best); fprintf(stderr,"it %d T %.3f total %ld\n",it,T,total);}
            } else {
                for(int t=0;t<ncol;t++){int c=cols[t];unsigned char tmp=L[r1][c];L[r1][c]=L[r2][c];L[r2][c]=tmp;}
            }
        }
        round++;
    }
    fprintf(stderr,"FINAL best %ld\n",best);
    return 0;
}
