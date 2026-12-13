#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <time.h>

#define MAXN 4096
static int D[3];
static int N;
static int nbr[MAXN][6];
static int deg[MAXN];

static uint64_t rs = 0x123456789abcdefULL;
static inline uint64_t rnd64(void){
    rs += 0x9E3779B97F4A7C15ULL;
    uint64_t z = rs;
    z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ULL;
    z = (z ^ (z >> 27)) * 0x94D049BB133111EBULL;
    return z ^ (z >> 31);
}
static inline int rnd(int n){ return (int)(rnd64() % (uint64_t)n); }

static int idof(int x,int y,int z){ return (x*D[1] + y)*D[2] + z; }
static void coords(int v,int*c){ c[2]=v%D[2]; int t=v/D[2]; c[1]=t%D[1]; c[0]=t/D[1]; }

static int buf[MAXN+400];
static int h,t;
static int inpath[MAXN];
static int cnt[MAXN];

static int bestpath[MAXN];
static int bestlen=0;
static const char *outfile="best4.txt";
static int heur=0;      /* 0: blocked-neighbour cost, 1: lookahead option count */
static int pacc=0;      /* percent chance to accept len-1 */
static int sidepref=85;
static int cur_sidepref=50;

static void savebest(void){
    FILE *f=fopen(outfile,"w"); if(!f) return;
    for(int i=0;i<bestlen;i++){int c[3];coords(bestpath[i],c);fprintf(f,"%d %d %d\n",c[0],c[1],c[2]);}
    fclose(f);
}
static inline void pushback(int v){ buf[++t]=v; inpath[v]=1; for(int k=0;k<deg[v];k++) cnt[nbr[v][k]]++; }
static inline void pushfront(int v){ buf[--h]=v; inpath[v]=1; for(int k=0;k<deg[v];k++) cnt[nbr[v][k]]++; }
static inline void popback(void){ int v=buf[t--]; inpath[v]=0; for(int k=0;k<deg[v];k++) cnt[nbr[v][k]]--; }
static inline void popfront(void){ int v=buf[h++]; inpath[v]=0; for(int k=0;k<deg[v];k++) cnt[nbr[v][k]]--; }
static void clearstate(void){ h=200; t=199; memset(inpath,0,sizeof(int)*N); memset(cnt,0,sizeof(int)*N); }

static inline int costof(int w,int e){
    int c=0;
    for(int k=0;k<deg[w];k++){ int u=nbr[w][k]; if(u!=e && cnt[u]>0) c++; }
    return c;
}
/* count valid extensions at endpoint e (not counting e itself as blocker) */
static inline int optcount(int e){
    int c=0;
    for(int k=0;k<deg[e];k++){ int w=nbr[e][k]; if(!inpath[w] && cnt[w]==1) c++; }
    return c;
}
static inline int cands(int e,int *out,int *cst){
    int m=0;
    for(int k=0;k<deg[e];k++){ int w=nbr[e][k]; if(!inpath[w] && cnt[w]==1){ cst[m]=costof(w,e); out[m]=w; m++; } }
    return m;
}
/* lookahead score of candidate w added at end e: total options afterwards */
static inline int lookahead(int w,int e,int other){
    int c=0;
    /* options at w */
    for(int k=0;k<deg[w];k++){ int u=nbr[w][k]; if(!inpath[u] && u!=e && cnt[u]==1) c++; }
    /* options at other end: cnt values changed for neighbours of w only */
    for(int k=0;k<deg[other];k++){
        int u=nbr[other][k];
        if(inpath[u]||u==w) continue;
        int cc=cnt[u]; if(cc==1){ /* w may have increased it */
            for(int j=0;j<deg[w];j++) if(nbr[w][j]==u){ cc=2; break; }
        }
        if(cc==1) c++;
    }
    return c;
}

static int grow(int strength){
    int added=0;
    for(;;){
        int co[8],cc[8],c1[8],s1[8];
        int e0=buf[h], e1=buf[t];
        int no=cands(e0,co,cc);
        int nc=cands(e1,c1,s1);
        if(no==0&&nc==0) break;
        int side;
        if(no==0) side=1; else if(nc==0) side=0;
        else if(heur==1){
            /* prefer end with more options */
            if(no>nc) side=(rnd(100)<cur_sidepref)?0:1;
            else if(nc>no) side=(rnd(100)<cur_sidepref)?1:0;
            else side=rnd(2);
        } else {
            int m0=99,m1=99;
            for(int i=0;i<no;i++) if(cc[i]<m0) m0=cc[i];
            for(int i=0;i<nc;i++) if(s1[i]<m1) m1=s1[i];
            if(m0<m1) side=(rnd(100)<cur_sidepref)?0:1;
            else if(m1<m0) side=(rnd(100)<cur_sidepref)?1:0;
            else side=rnd(2);
        }
        int *cand=side?c1:co, *cst=side?s1:cc; int m=side?nc:no;
        int other = side? e0 : e1;
        int wts[8],wsum=0;
        if(heur==0){
            int mc=99; for(int i=0;i<m;i++) if(cst[i]<mc) mc=cst[i];
            for(int i=0;i<m;i++){
                int d=cst[i]-mc,wgt;
                if(strength<=0) wgt=(d==0)?1:0;
                else if(strength==1) wgt=(d==0)?4:((d==1)?2:1);
                else wgt=(d==0)?8:((d==1)?4:((d==2)?2:1));
                wts[i]=wgt; wsum+=wgt;
            }
        } else {
            int sc[8],mx=-1;
            for(int i=0;i<m;i++){ sc[i]=lookahead(cand[i],side?e1:e0,other); if(sc[i]>mx) mx=sc[i]; }
            for(int i=0;i<m;i++){
                int d=mx-sc[i],wgt;
                if(strength<=0) wgt=(d==0)?1:0;
                else if(strength==1) wgt=(d==0)?4:((d==1)?2:1);
                else wgt=(d==0)?8:((d==1)?4:((d==2)?2:1));
                wts[i]=wgt; wsum+=wgt;
            }
        }
        int pick=rnd(wsum),ci=0;
        for(ci=0;ci<m-1;ci++){ if(pick<wts[ci]) break; pick-=wts[ci]; }
        if(side==1) pushback(cand[ci]); else pushfront(cand[ci]);
        added++;
    }
    return added;
}

static void savecur(void){
    int len=t-h+1;
    if(len>bestlen){ bestlen=len; for(int i=0;i<len;i++) bestpath[i]=buf[h+i]; savebest(); fprintf(stderr,"best %d\n",bestlen); }
}
static int cur[MAXN]; static int curlen=0;

int main(int argc,char**argv){
    double tlim=(argc>1)?atof(argv[1]):10.0;
    int a=(argc>2)?atoi(argv[2]):7, b=(argc>3)?atoi(argv[3]):8, c=(argc>4)?atoi(argv[4]):9;
    if(argc>5) rs=(uint64_t)strtoull(argv[5],0,10)*0x9E3779B97F4A7C15ULL+12345;
    if(argc>6) heur=atoi(argv[6]);
    if(argc>7) pacc=atoi(argv[7]);
    if(argc>8) sidepref=atoi(argv[8]);
    if(argc>9) outfile=argv[9];
    D[0]=a;D[1]=b;D[2]=c;N=a*b*c;
    for(int x=0;x<a;x++)for(int y=0;y<b;y++)for(int z=0;z<c;z++){
        int v=idof(x,y,z),m=0;
        if(a>2){ nbr[v][m++]=idof((x+1)%a,y,z); nbr[v][m++]=idof((x+a-1)%a,y,z); }
        else if(a==2){ nbr[v][m++]=idof((x+1)%a,y,z); }
        if(b>2){ nbr[v][m++]=idof(x,(y+1)%b,z); nbr[v][m++]=idof(x,(y+b-1)%b,z); }
        else if(b==2){ nbr[v][m++]=idof(x,(y+1)%b,z); }
        if(c>2){ nbr[v][m++]=idof(x,y,(z+1)%c); nbr[v][m++]=idof(x,y,(z+c-1)%c); }
        else if(c==2){ nbr[v][m++]=idof(x,y,(z+1)%c); }
        deg[v]=m;
    }
    clock_t start=clock();
    long iters=0;
    clearstate(); pushback(rnd(N)); grow(1); savecur();
    curlen=t-h+1; memcpy(cur,buf+h,sizeof(int)*curlen);
    long sinceimp=0;
    while(1){
        if(((double)(clock()-start))/CLOCKS_PER_SEC>tlim) break;
        iters++;
        clearstate();
        for(int i=0;i<curlen;i++) pushback(cur[i]);
        int r=rnd(100), cut;
        if(r<50) cut=1+rnd(3);
        else if(r<85) cut=1+rnd(curlen/3+1);
        else cut=1+rnd(curlen/2+1);
        if(cut>=curlen) cut=curlen-1;
        if(rnd(2)){ for(int i=h,j=t;i<j;i++,j--){int tmp=buf[i];buf[i]=buf[j];buf[j]=tmp;} }
        for(int i=0;i<cut&&t>h;i++) popback();
        if(sidepref<0){ static const int tab[7]={15,20,25,30,40,50,85}; cur_sidepref=tab[rnd(7)]; } else cur_sidepref=sidepref;
        grow(rnd(3));
        int len=t-h+1;
        if(len>=curlen || (len==curlen-1 && rnd(100)<pacc)){
            curlen=len; memcpy(cur,buf+h,sizeof(int)*len); savecur(); sinceimp=0;
        }
        sinceimp++;
        if(sinceimp>300000){ clearstate(); for(int i=0;i<bestlen;i++) pushback(bestpath[i]); curlen=bestlen; memcpy(cur,bestpath,sizeof(int)*bestlen); sinceimp=0; }
    }
    fprintf(stderr,"N=%d iters %ld best %d\n",N,iters,bestlen);
    printf("%d\n",bestlen);
    return 0;
}
