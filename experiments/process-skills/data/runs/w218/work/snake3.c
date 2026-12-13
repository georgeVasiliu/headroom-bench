#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#include <math.h>

#define NX 7
#define NY 8
#define NZ 9
#define N (NX*NY*NZ)
#define MAXOP (8*N+16)

static int nbr[N][6];
static int inP[N], cnt[N];
static int buf[2*N], h, t;
static int bv[N], bn;
static int save[N], saveL;
static int bestPath[N], bestL = 0;
static unsigned long long rs;
static double PMIN = 0.85;
static const char *outfile = "/work/best.txt";

static int opT[MAXOP], opV[MAXOP], nops;

static inline unsigned long long rnd(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline int rndint(int n){ return (int)(rnd()%(unsigned long long)n); }
static inline double rndd(void){ return (double)(rnd()>>11)/9007199254740992.0; }

static int vid(int x,int y,int z){ return (x*NY+y)*NZ+z; }

static void build(void){
  int x,y,z,k;
  for(x=0;x<NX;x++)for(y=0;y<NY;y++)for(z=0;z<NZ;z++){
    int v=vid(x,y,z); k=0;
    nbr[v][k++]=vid((x+1)%NX,y,z);
    nbr[v][k++]=vid((x+NX-1)%NX,y,z);
    nbr[v][k++]=vid(x,(y+1)%NY,z);
    nbr[v][k++]=vid(x,(y+NY-1)%NY,z);
    nbr[v][k++]=vid(x,y,(z+1)%NZ);
    nbr[v][k++]=vid(x,y,(z+NZ-1)%NZ);
  }
}
static inline void addv(int v){ inP[v]=1; for(int i=0;i<6;i++) cnt[nbr[v][i]]++; }
static inline void remv(int v){ inP[v]=0; for(int i=0;i<6;i++) cnt[nbr[v][i]]--; }
static inline int isadj(int a,int b){ for(int i=0;i<6;i++) if(nbr[a][i]==b) return 1; return 0; }
static inline int onward(int u){
  int s=0;
  for(int j=0;j<6;j++){ int w=nbr[u][j]; if(!inP[w]&&cnt[w]==0) s++; }
  return s;
}

static int addU[2*N], addH[2*N];
static int bestU[2*N], bestH[2*N], bestdepth, bestspl;
static int gbudget, gnodes, gdepth, gbestlen;

static void dfs(void){
  int curlen=t-h+1;
  if(curlen>gbestlen){ gbestlen=curlen; bestdepth=gdepth; bestspl=-1; memcpy(bestU,addU,sizeof(int)*gdepth); memcpy(bestH,addH,sizeof(int)*gdepth); }
  if(gnodes>=gbudget) return;
  gnodes++;
  if(bn>=2){
    int e=buf[h];
    if((cnt[bv[0]]==1&&isadj(bv[0],e))||(cnt[bv[bn-1]]==1&&isadj(bv[bn-1],e))){
      if(curlen+bn>gbestlen){ gbestlen=curlen+bn; bestdepth=gdepth; bestspl=0; memcpy(bestU,addU,sizeof(int)*gdepth); memcpy(bestH,addH,sizeof(int)*gdepth); }
      return;
    }
    e=buf[t];
    if((cnt[bv[0]]==1&&isadj(bv[0],e))||(cnt[bv[bn-1]]==1&&isadj(bv[bn-1],e))){
      if(curlen+bn>gbestlen){ gbestlen=curlen+bn; bestdepth=gdepth; bestspl=1; memcpy(bestU,addU,sizeof(int)*gdepth); memcpy(bestH,addH,sizeof(int)*gdepth); }
      return;
    }
  }
  int cand[12], chead[12], sc[12], nc=0;
  int e=buf[h];
  for(int i=0;i<6;i++){int u=nbr[e][i]; if(!inP[u]&&cnt[u]==1){ cand[nc]=u; chead[nc]=1; sc[nc]=onward(u); nc++; }}
  e=buf[t];
  for(int i=0;i<6;i++){int u=nbr[e][i]; if(!inP[u]&&cnt[u]==1){ cand[nc]=u; chead[nc]=0; sc[nc]=onward(u); nc++; }}
  /* insertion sort by score, random tiebreak */
  for(int i=1;i<nc;i++){
    int u=cand[i], hd=chead[i], s=sc[i], j=i-1;
    while(j>=0 && (sc[j]>s || (sc[j]==s && (rnd()&1)))){ cand[j+1]=cand[j]; chead[j+1]=chead[j]; sc[j+1]=sc[j]; j--; }
    cand[j+1]=u; chead[j+1]=hd; sc[j+1]=s;
  }
  if(nc>1 && rndd()>PMIN){ /* randomize order fully */
    for(int i=nc-1;i>0;i--){ int k=rndint(i+1); int a=cand[i];cand[i]=cand[k];cand[k]=a; int b=chead[i];chead[i]=chead[k];chead[k]=b; }
  }
  for(int i=0;i<nc;i++){
    if(gnodes>=gbudget) return;
    int u=cand[i], hd=chead[i];
    if(hd) buf[--h]=u; else buf[++t]=u;
    addv(u); addU[gdepth]=u; addH[gdepth]=hd; gdepth++;
    dfs();
    gdepth--;
    if(hd){ remv(buf[h]); h++; } else { remv(buf[t]); t--; }
  }
}

static void grow_plain(void){
  for(;;){
    int hcand[6], tcand[6], hc=0, tc=0;
    int e=buf[h];
    for(int i=0;i<6;i++){int u=nbr[e][i]; if(!inP[u]&&cnt[u]==1) hcand[hc++]=u;}
    e=buf[t];
    for(int i=0;i<6;i++){int u=nbr[e][i]; if(!inP[u]&&cnt[u]==1) tcand[tc++]=u;}
    if(!hc&&!tc) return;
    int useHead;
    if(!hc) useHead=0; else if(!tc) useHead=1;
    else if(hc<tc) useHead=1; else if(tc<hc) useHead=0; else useHead=rndint(2);
    int *cand = useHead?hcand:tcand; int nc = useHead?hc:tc;
    int pick;
    if(nc>1 && rndd()>PMIN) pick=rndint(nc);
    else {
      int bs=1000,bn2=0,bidx[6];
      for(int i=0;i<nc;i++){ int s=onward(cand[i]);
        if(s<bs){bs=s;bidx[0]=i;bn2=1;} else if(s==bs){bidx[bn2++]=i;} }
      pick=bidx[rndint(bn2)];
    }
    int u=cand[pick];
    if(useHead){ buf[--h]=u; opT[nops]=0; opV[nops++]=u; }
    else { buf[++t]=u; opT[nops]=1; opV[nops++]=u; }
    addv(u);
  }
}

static void savebest(void){
  FILE *f=fopen(outfile,"w");
  for(int i=h;i<=t;i++){
    int v=buf[i]; int z=v%NZ; int y=(v/NZ)%NY; int x=v/(NZ*NY);
    fprintf(f,"%d %d %d\n",x,y,z);
  }
  fclose(f);
}

int main(int argc,char**argv){
  build();
  double tl = argc>1?atof(argv[1]):30.0;
  unsigned long long seed = argc>2?strtoull(argv[2],0,10):12345;
  if(argc>3) outfile=argv[3];
  gbudget = argc>4?atoi(argv[4]):200;
  long long STALL = argc>5?atoll(argv[5]):2000;
  rs = seed*0x9E3779B97F4A7C15ULL + 0x1234567ULL;
  if(!rs) rs=1;
  clock_t t0=clock();
  long long iters=0, improves=0;

  while((double)(clock()-t0)/CLOCKS_PER_SEC < tl){
    memset(inP,0,sizeof inP); memset(cnt,0,sizeof cnt);
    h=t=N; nops=0; bn=0;
    int v=rndint(N);
    buf[N]=v; addv(v);
    PMIN=0.85;
    grow_plain();
    int curL=t-h+1;
    if(curL>bestL){ bestL=curL; memcpy(bestPath,buf+h,sizeof(int)*curL); savebest(); improves++; }
    long long stall=0;
    while((double)(clock()-t0)/CLOCKS_PER_SEC < tl && stall < STALL){
      iters++;
      int L=t-h+1;
      if(L<3) break;
      memcpy(save, buf+h, sizeof(int)*L); saveL=L;
      nops=0; bn=0;
      PMIN = 0.55+0.45*rndd();
      double r=rndd();
      if(r<0.35){
        int maxk=L-2; if(maxk<1) maxk=1;
        int lim=(maxk<25)?maxk:25;
        int q=1+rndint(lim);
        int j=L-q; if(j<1){ q=L-1; j=1; }
        for(int i=0;i<q;i++){ remv(save[j+i]); opT[nops]=4; opV[nops++]=save[j+i]; }
        t=h+j-1;
        grow_plain();
      } else {
        int maxb=L-2; if(maxb<2) maxb=2;
        int limb=(maxb<L/2)?maxb:(L/2);
        if(limb<2) limb=2;
        bn=2+rndint(limb-1);
        if(bn>maxb) bn=maxb;
        int maxq=L-bn-1; if(maxq<1) maxq=1;
        int limq=(maxq<10)?maxq:10;
        int q=1+rndint(limq);
        int j=L-q-bn;
        if(j<1){ bn=L-2; q=1; j=1; }
        for(int i=0;i<bn;i++) bv[i]=save[j+q+i];
        for(int i=0;i<q;i++){ remv(save[j+i]); opT[nops]=4; opV[nops++]=save[j+i]; }
        t=h+j-1;
        gdepth=0; gnodes=0; gbestlen=t-h+1; bestdepth=0; bestspl=-1;
        dfs();
        for(int d=0;d<bestdepth;d++){
          int u=bestU[d];
          if(bestH[d]){ buf[--h]=u; opT[nops]=0; opV[nops++]=u; }
          else { buf[++t]=u; opT[nops]=1; opV[nops++]=u; }
          addv(u);
        }
        if(bestspl==0 || bestspl==1){
          /* rebuild full path: A(new) + B */
          static int tmp[2*N]; int m=0;
          if(bestspl==1){
            for(int i=h;i<=t;i++) tmp[m++]=buf[i];
            int e=buf[t];
            if(cnt[bv[0]]==1&&isadj(bv[0],e)){ for(int i=0;i<bn;i++) tmp[m++]=bv[i]; }
            else { for(int i=bn-1;i>=0;i--) tmp[m++]=bv[i]; }
          } else {
            int e=buf[h];
            if(cnt[bv[0]]==1&&isadj(bv[0],e)){ for(int i=bn-1;i>=0;i--) tmp[m++]=bv[i]; }
            else { for(int i=0;i<bn;i++) tmp[m++]=bv[i]; }
            for(int i=h;i<=t;i++) tmp[m++]=buf[i];
          }
          memcpy(buf+N-m,tmp,sizeof(int)*m);
          h=N-m; t=N-1; bn=0;
        } else {
          for(int i=0;i<bn;i++){ remv(bv[i]); opT[nops]=4; opV[nops++]=bv[i]; }
          bn=0;
          grow_plain();
        }
      }
      int newL=t-h+1;
      if(newL>bestL){ bestL=newL; memcpy(bestPath,buf+h,sizeof(int)*newL); savebest(); improves++; stall=0; }
      else stall++;
      if(newL>=saveL){ }
      else {
        for(int i=nops-1;i>=0;i--){
          int typ=opT[i], u=opV[i];
          if(typ==0||typ==1) remv(u); else addv(u);
        }
        memcpy(buf+N-saveL, save, sizeof(int)*saveL);
        h=N-saveL; t=N-1;
      }
    }
  }
  fprintf(stderr,"best=%d improves=%lld iters=%lld\n",bestL,improves,iters);
  {
    FILE *f=fopen(outfile,"w");
    for(int i=0;i<bestL;i++){
      int v=bestPath[i]; int z=v%NZ; int y=(v/NZ)%NY; int x=v/(NZ*NY);
      fprintf(f,"%d %d %d\n",x,y,z);
    }
    fclose(f);
  }
  return 0;
}
