#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#include <math.h>

#define D0 7
#define D1 8
#define D2 9
#define NV (D0*D1*D2)
#define CAP 1400

int nbr[NV][6];
int inS[NV], cnt[NV];
int buf[CAP], lo, hi;
int bestLen = 0, bestBuf[CAP];
unsigned rs = 88172645u;
int endmode = 0;   /* 0 both, 1 only-hi */

static inline unsigned rnd(void){ rs ^= rs<<13; rs ^= rs>>17; rs ^= rs<<5; return rs; }
static inline int idx(int x,int y,int z){ return (x*D1+y)*D2+z; }
static double now(void){ return (double)clock()/(double)CLOCKS_PER_SEC; }

void build(void){
    int x,y,z,k;
    for(x=0;x<D0;x++)for(y=0;y<D1;y++)for(z=0;z<D2;z++){
        int v=idx(x,y,z); k=0;
        nbr[v][k++]=idx((x+1)%D0,y,z);
        nbr[v][k++]=idx((x+D0-1)%D0,y,z);
        nbr[v][k++]=idx(x,(y+1)%D1,z);
        nbr[v][k++]=idx(x,(y+D1-1)%D1,z);
        nbr[v][k++]=idx(x,y,(z+1)%D2);
        nbr[v][k++]=idx(x,y,(z+D2-1)%D2);
    }
}

void saveBest(const char *fn){
    FILE *f=fopen(fn,"w");
    if(!f) return;
    for(int i=0;i<bestLen;i++){
        int v=bestBuf[i];
        int z=v%D2, t=v/D2, y=t%D1, x=t/D1;
        fprintf(f,"%d %d %d\n",x,y,z);
    }
    fclose(f);
}

static inline int onward(int v){
    int c=0;
    for(int k=0;k<6;k++){ int w=nbr[v][k]; if(!inS[w] && cnt[w]==0) c++; }
    return c;
}

void loadPath(int *p,int n){
    memset(inS,0,NV*sizeof(int)); memset(cnt,0,NV*sizeof(int));
    lo=CAP/2; hi=lo+n-1;
    for(int i=0;i<n;i++){
        int v=p[i]; buf[lo+i]=v; inS[v]=1;
        for(int k=0;k<6;k++) cnt[nbr[v][k]]++;
    }
}

int grow(int randpct){
    while(1){
        int eA=buf[lo], eB=buf[hi];
        int cand[2][6], nc[2]={0,0};
        int ns = 2;
        for(int side=(endmode?1:0); side<ns; side++){
            int e = side? eB: eA;
            nc[side]=0;
            for(int k=0;k<6;k++){
                int v=nbr[e][k];
                if(!inS[v] && cnt[v]==1) cand[side][nc[side]++]=v;
            }
        }
        
        int side;
        if(nc[0]==0&&nc[1]==0) break;
        if(nc[0]==0) side=1; else if(nc[1]==0) side=0;
        else side = (nc[0]<nc[1]) ? 0 : (nc[1]<nc[0]? 1 : (int)(rnd()&1));
        int n=nc[side]; int *cd=cand[side];
        int pick;
        if((int)(rnd()%100) < randpct) pick = (int)(rnd()%n);
        else {
            int bo=99, nb=0, bidx[6];
            for(int i=0;i<n;i++){ int o=onward(cd[i]); if(o<bo){bo=o;nb=0;bidx[nb++]=i;} else if(o==bo) bidx[nb++]=i; }
            pick = bidx[rnd()%nb];
        }
        int v=cd[pick];
        inS[v]=1;
        for(int k=0;k<6;k++) cnt[nbr[v][k]]++;
        if(side==0) buf[--lo]=v; else buf[++hi]=v;
    }
    return hi-lo+1;
}

int main(int argc,char**argv){
    double tlim = argc>1 ? atof(argv[1]) : 10.0;
    int randpct = argc>2 ? atoi(argv[2]) : 5;
    if(argc>3) rs = (unsigned)atoi(argv[3]);
    if(argc>4) endmode = atoi(argv[4]);
    int warm = argc>5 ? atoi(argv[5]) : 1; /* 1 = SA accept worse, 0 = strict */
    build();
    static int cur[CAP]; int curLen=0;
    { FILE *f=fopen("solution.txt","r");
      if(f){ static int pp[NV]; int n=0,x,y,z;
        while(n<NV && fscanf(f,"%d %d %d",&x,&y,&z)==3){ if(x>=0&&x<D0&&y>=0&&y<D1&&z>=0&&z<D2) pp[n++]=idx(x,y,z); }
        fclose(f);
        int ok=(n>0); static int seen[NV]; memset(seen,0,sizeof seen);
        for(int i=0;i<n;i++){ if(seen[pp[i]]) ok=0; seen[pp[i]]=1; }
        for(int i=0;i+1<n;i++){ int a=0; for(int k=0;k<6;k++) if(nbr[pp[i]][k]==pp[i+1]) a=1; if(!a) ok=0; }
        for(int i=0;i<n&&ok;i++) for(int j=i+2;j<n&&ok;j++) for(int k=0;k<6;k++) if(nbr[pp[i]][k]==pp[j]) ok=0;
        if(ok){ bestLen=n; memcpy(bestBuf,pp,n*sizeof(int)); curLen=n; memcpy(cur,pp,n*sizeof(int)); fprintf(stderr,"loaded %d\n",n); }
      } }
    double t0=now();
    long iters=0, impr=0;
    while(now()-t0 < tlim*0.05 && curLen==0){
        loadPath((int[]){ (int)(rnd()%NV) },1);
        int L=grow(randpct);
        iters++;
        if(L>curLen){ curLen=L; memcpy(cur,buf+lo,L*sizeof(int)); }
        if(L>bestLen){ bestLen=L; memcpy(bestBuf,buf+lo,L*sizeof(int)); impr++; fprintf(stderr,"t=%.2f best=%d\n",now()-t0,bestLen);}
    }
    if(curLen>0) loadPath(cur,curLen);
    while(now()-t0 < tlim){
        int i,j;
        int m=(int)(rnd()%100);
        if(m<30){
            int keep = curLen-1-(int)(rnd()%10); if(keep<1) keep=1;
            i=0; j=keep-1;
        } else if(m<60){
            int keep = curLen-1-(int)(rnd()%10); if(keep<1) keep=1;
            i=curLen-keep; j=curLen-1;
        } else if(m<90){
            i=(int)(rnd()%curLen); j=i+(int)(rnd()%(curLen-i));
            if(j-i+1>curLen-1) j=curLen-1;
        } else {
            loadPath((int[]){ (int)(rnd()%NV) },1);
            int L=grow(randpct); iters++;
            if(L>curLen){ curLen=L; memcpy(cur,buf+lo,L*sizeof(int)); }
            if(L>bestLen){ bestLen=L; memcpy(bestBuf,buf+lo,L*sizeof(int)); impr++; fprintf(stderr,"t=%.2f best=%d\n",now()-t0,bestLen);}
            continue;
        }
        loadPath(cur+i, j-i+1);
        int L=grow(randpct);
        iters++;
        if(L>bestLen){ bestLen=L; memcpy(bestBuf,buf+lo,L*sizeof(int)); impr++; fprintf(stderr,"t=%.2f best=%d\n",now()-t0,bestLen);}
        if(L>=curLen) { curLen=L; memcpy(cur,buf+lo,L*sizeof(int)); }
        else if(warm && L>=curLen-6 && (rnd()%100)<20){ curLen=L; memcpy(cur,buf+lo,L*sizeof(int)); }
    }
    fprintf(stderr,"best=%d iters=%ld impr=%ld rand=%d em=%d\n",bestLen,iters,impr,randpct,endmode);
    saveBest("solution.txt");
    printf("SCORE %d\n",bestLen);
    return 0;
}
