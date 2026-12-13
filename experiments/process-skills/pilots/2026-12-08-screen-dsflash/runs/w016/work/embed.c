#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>

#define M 30
#define N 33
#define BMAX 2000

static int nb;
static int basev[BMAX][M];
static unsigned long long bm[BMAX][33][2];
static unsigned int stamp[33][65];
static unsigned int cur=0;

static unsigned long long rs;
static inline unsigned long long xr(void){unsigned long long x=rs;x^=x<<13;x^=x>>7;x^=x<<17;rs=x;return x;}
static inline int rnd(int n){return (int)(xr()%(unsigned)n);}
static inline double rndd(void){return (double)(xr()>>11)*(1.0/9007199254740992.0);}

static inline int bitget(unsigned long long *w,int D){
    int wi = D>>6; int b=D&63;
    return (int)((w[wi]>>b)&1ULL);
}
static inline void bitset(unsigned long long *w,int D){
    int wi=D>>6; int b=D&63;
    w[wi] |= (1ULL<<b);
}

static void addbase(const int*b){
    int i,j;
    for(i=0;i<M;i++) basev[nb][i]=b[i];
    memset(bm[nb],0,sizeof(bm[nb]));
    for(i=0;i<M;i++)for(j=i+1;j<M;j++){
        int h=j-i, D=b[j]-b[i]+32;
        bitset(bm[nb][h],D);
    }
    nb++;
}

static void add_sym(int *b){
    int i; int t[M];
    /* f1 */ addbase(b);
    /* f2 = M-1-b */
    for(i=0;i<M;i++) t[i]=M-1-b[i]; addbase(t);
    /* f3 = b reversed */
    for(i=0;i<M;i++) t[i]=b[M-1-i]; addbase(t);
    /* f4 = M-1-b reversed */
    for(i=0;i<M;i++) t[i]=M-1-b[M-1-i]; addbase(t);
    /* inverse g */
    {int g[M]; for(i=0;i<M;i++) g[b[i]]=i;
     addbase(g);
     for(i=0;i<M;i++) t[i]=M-1-g[i]; addbase(t);
     for(i=0;i<M;i++) t[i]=g[M-1-i]; addbase(t);
     for(i=0;i<M;i++) t[i]=M-1-g[M-1-i]; addbase(t);
    }
}

static int evalc(int id,int*c,int*r){
    int isc[N], isr[N];
    int oldcol[M], oldrow[M];
    int i,j,k;
    for(i=0;i<N;i++){isc[i]=0;isr[i]=0;}
    for(k=0;k<3;k++){isc[c[k]]=1;isr[r[k]]=1;}
    j=0; for(i=0;i<N;i++) if(!isc[i]) oldcol[j++]=i;
    j=0; for(i=0;i<N;i++) if(!isr[i]) oldrow[j++]=i;
    cur++;
    int nd=0;
    int const *bb=basev[id];
    unsigned long long (*bmp)[2]=bm[id];
    int ox[M]; for(i=0;i<M;i++) ox[i]=oldcol[i];
    int oy[M]; for(i=0;i<M;i++) oy[i]=oldrow[bb[i]];
    for(k=0;k<3;k++){
        int cx=c[k], rx=r[k];
        for(i=0;i<M;i++){
            int dx=cx-ox[i], dy=rx-oy[i];
            if(dx<0){dx=-dx;dy=-dy;}
            int D=dy+32;
            if(bitget(bmp[dx],D)) continue;
            if(stamp[dx][D]==cur) continue;
            stamp[dx][D]=cur; nd++;
        }
        for(j=k+1;j<3;j++){
            int dx=cx-c[j], dy=rx-r[j];
            if(dx<0){dx=-dx;dy=-dy;}
            int D=dy+32;
            if(bitget(bmp[dx],D)) continue;
            if(stamp[dx][D]==cur) continue;
            stamp[dx][D]=cur; nd++;
        }
    }
    return M*(M-1)/2 + nd;
}

int main(int argc,char**argv){
    double tlim = argc>1? atof(argv[1]) : 3.0;
    long seed = argc>2? atol(argv[2]) : 1;
    const char *outp = argc>3? argv[3] : "/work/emb_best.txt";
    long iters = argc>4? atol(argv[4]) : 200000;
    rs=(unsigned long long)seed*2862933555777941757ULL+3037000493ULL;
    if(!rs) rs=88172645463325252ULL;
    FILE*f=fopen("/work/bases30.txt","r");
    if(!f){fprintf(stderr,"no bases\n");return 1;}
    int b[M];
    while(1){
        int ok=1,i;
        for(i=0;i<M;i++){ if(fscanf(f,"%d",&b[i])!=1){ok=0;break;} b[i]-=1; }
        if(!ok) break;
        add_sym(b);
    }
    fclose(f);
    fprintf(stderr,"bases: %d\n",nb);

    clock_t t0=clock();
    int best=-1; int bc[3],br[3],bid=0;
    double T0=1.2,T1=0.15;
    long tot=0;
    while(1){
        if((double)(clock()-t0)/CLOCKS_PER_SEC > tlim) break;
        int id=rnd(nb);
        int c[3],r[3];
        int i,j;
        for(i=0;i<3;i++){ c[i]=rnd(N); }
        for(i=0;i<3;i++){ r[i]=rnd(N); }
        /* ensure distinct cols/rows */
        int bad=0;
        for(i=0;i<3;i++)for(j=i+1;j<3;j++){ if(c[i]==c[j]||r[i]==r[j]) bad=1; }
        if(bad) continue;
        int curval=evalc(id,c,r);
        long k;
        for(k=0;k<iters;k++){
            double T = T0*pow(T1/T0,(double)k/(double)iters);
            int which=rnd(3);
            int nc[3],nr[3];
            nc[0]=c[0];nc[1]=c[1];nc[2]=c[2];
            nr[0]=r[0];nr[1]=r[1];nr[2]=r[2];
            if(rnd(2)){
                int v=rnd(N); 
                if(v==c[0]||v==c[1]||v==c[2]) continue;
                nc[which]=v;
            } else {
                int v=rnd(N);
                if(v==r[0]||v==r[1]||v==r[2]) continue;
                nr[which]=v;
            }
            int nv=evalc(id,nc,nr);
            int d=nv-curval;
            if(d>=0 || rndd()<exp((double)d/T)){
                c[0]=nc[0];c[1]=nc[1];c[2]=nc[2];
                r[0]=nr[0];r[1]=nr[1];r[2]=nr[2];
                curval=nv;
                if(curval>best){
                    best=curval; bid=id;
                    bc[0]=c[0];bc[1]=c[1];bc[2]=c[2];
                    br[0]=r[0];br[1]=r[1];br[2]=r[2];
                    /* build permutation */
                    int per[N];
                    int isc[N],isr[N];
                    for(i=0;i<N;i++){isc[i]=0;isr[i]=0;}
                    for(i=0;i<3;i++){isc[bc[i]]=1;isr[br[i]]=1;}
                    int oc[M],orw[M];
                    j=0;for(i=0;i<N;i++) if(!isc[i]) oc[j++]=i;
                    j=0;for(i=0;i<N;i++) if(!isr[i]) orw[j++]=i;
                    for(i=0;i<M;i++) per[oc[i]]=orw[basev[bid][i]]+1;
                    for(i=0;i<3;i++) per[bc[i]]=br[i]+1;
                    FILE*g=fopen(outp,"w");
                    for(i=0;i<N;i++) fprintf(g,"%d ",per[i]);
                    fprintf(g,"\n"); fclose(g);
                    fprintf(stderr,"emb best %d (base %d)\n",best,bid); fflush(stderr);
                }
            }
            tot++;
        }
    }
    printf("EMB BEST %d iters %ld\n",best,tot);
    return 0;
}
