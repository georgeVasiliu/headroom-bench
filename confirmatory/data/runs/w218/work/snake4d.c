#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#define NX 7
#define NY 8
#define NZ 9
#define N (NX*NY*NZ)
#define MAXOP (8*N+16)

static int nbr[N][6];
static unsigned long long adjm[N];
static int inP[N], cnt[N];
static int buf[2*N], h, t;      /* component A */
static int bbuf[2*N], h2, t2;   /* component B (t2<h2 => empty) */
static int save[N], saveL;
static int bestPath[N], bestL = 0;
static unsigned long long rs;
static double PMIN = 0.85;
static const char *outfile = "/work/best.txt";
static int opT[MAXOP], opV[MAXOP], nops;
static int g_j,g_q,g_bn,g_join,g_saveL,g_aL,g_bL,g_ba,g_bb,g_uv;

static inline unsigned long long rnd(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline int rndint(int n){ return (int)(rnd()%(unsigned long long)n); }
static inline double rndd(void){ return (double)(rnd()>>11)/9007199254740992.0; }
static inline int isadj(int a,int b){ return (int)((adjm[a]>>b)&1ULL); }
static int vid(int x,int y,int z){ return (x*NY+y)*NZ+z; }

static void build(void){
  int x,y,z,k;
  for(int v=0;v<N;v++) adjm[v]=0;
  for(x=0;x<NX;x++)for(y=0;y<NY;y++)for(z=0;z<NZ;z++){
    int v=vid(x,y,z); k=0;
    nbr[v][k++]=vid((x+1)%NX,y,z);
    nbr[v][k++]=vid((x+NX-1)%NX,y,z);
    nbr[v][k++]=vid(x,(y+1)%NY,z);
    nbr[v][k++]=vid(x,(y+NY-1)%NY,z);
    nbr[v][k++]=vid(x,y,(z+1)%NZ);
    nbr[v][k++]=vid(x,y,(z+NZ-1)%NZ);
    for(int i=0;i<6;i++) adjm[v]|=1ULL<<nbr[v][i];
  }
}
static inline void addv(int v){ inP[v]=1; for(int i=0;i<6;i++) cnt[nbr[v][i]]++; }
static inline void remv(int v){ inP[v]=0; for(int i=0;i<6;i++) cnt[nbr[v][i]]--; }
static inline int onward(int u){
  int s=0;
  for(int j=0;j<6;j++){ int w=nbr[u][j]; if(!inP[w]&&cnt[w]==0) s++; }
  return s;
}

/* ---- DFS over up to 4 fronts ---- */
static int addU[2*N], addF[2*N];
static int bU1[2*N], bF1[2*N]; static int bd1, bkind, bUv, bAend, bBend, blen1;
static int bU0[2*N], bF0[2*N]; static int bd0, blen0;
static int gbudget, gnodes, gdepth;

static void dfs(void){
  int aL=t-h+1;
  int bL=(t2>=h2)?(t2-h2+1):0;
  if(aL>blen0){ blen0=aL; bd0=gdepth; memcpy(bU0,addU,sizeof(int)*gdepth); memcpy(bF0,addF,sizeof(int)*gdepth); }
  if(bL>0){
    for(int fa=0;fa<2;fa++){
      int ea=(fa==0)?buf[h]:buf[t];
      for(int fb=0;fb<2;fb++){
        int eb=(fb==0)?bbuf[h2]:bbuf[t2];
        for(int i=0;i<6;i++){
          int u=nbr[ea][i];
          if(!inP[u] && cnt[u]==2 && isadj(u,eb)){
            int len=aL+1+bL;
            if(len>blen1){ blen1=len; bd1=gdepth; bkind=1; bUv=u; bAend=fa; bBend=fb;
              memcpy(bU1,addU,sizeof(int)*gdepth); memcpy(bF1,addF,sizeof(int)*gdepth); }
          }
        }
      }
    }
  }
  if(gnodes>=gbudget) return;
  gnodes++;
  int cand[24], cf[24], nc=0;
  for(int f=0;f<4;f++){
    if(f>=2 && bL==0) continue;
    int e = (f==0)?buf[h]:((f==1)?buf[t]:((f==2)?bbuf[h2]:bbuf[t2]));
    for(int i=0;i<6;i++){ int u=nbr[e][i]; if(!inP[u]&&cnt[u]==1){ cand[nc]=u; cf[nc]=f; nc++; } }
  }
  if(nc>1){
    if(rndd()>PMIN){
      for(int i=nc-1;i>0;i--){ int k=rndint(i+1); int a=cand[i];cand[i]=cand[k];cand[k]=a; int b2=cf[i];cf[i]=cf[k];cf[k]=b2; }
    } else {
      /* sort by onward score */
      int sc[24];
      for(int i=0;i<nc;i++) sc[i]=onward(cand[i]);
      for(int i=1;i<nc;i++){
        int u=cand[i],f=cf[i],s=sc[i],j=i-1;
        while(j>=0 && sc[j]>s){ cand[j+1]=cand[j]; cf[j+1]=cf[j]; sc[j+1]=sc[j]; j--; }
        cand[j+1]=u; cf[j+1]=f; sc[j+1]=s;
      }
    }
  }
  for(int i=0;i<nc;i++){
    if(gnodes>=gbudget) return;
    int u=cand[i], f=cf[i];
    if(f==0) buf[--h]=u; else if(f==1) buf[++t]=u; else if(f==2) bbuf[--h2]=u; else bbuf[++t2]=u;
    addv(u); addU[gdepth]=u; addF[gdepth]=f; gdepth++;
    dfs();
    gdepth--;
    if(f==0){ remv(buf[h]); h++; } else if(f==1){ remv(buf[t]); t--; } else if(f==2){ remv(bbuf[h2]); h2++; } else { remv(bbuf[t2]); t2--; }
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


static int markv[N];
static void validate(const char*tag){
  int L=t-h+1;
  memset(markv,0,sizeof markv);
  for(int i=h;i<=t;i++){ int v=buf[i]; if(markv[v]){ fprintf(stderr,"DUP %s i=%d v=%d L=%d\n",tag,i,v,L); exit(1);} markv[v]=1; }
  int tot=0; for(int v=0;v<N;v++) if(inP[v]) tot++;
  if(tot!=L){ fprintf(stderr,"INP %s L=%d tot=%d\n",tag,L,tot); exit(1);}
  for(int i=h;i<=t;i++){
    int v=buf[i];
    int exp = (L==1)?0:((i==h||i==t)?1:2);
    if(cnt[v]!=exp){ fprintf(stderr,"CNT %s i=%d v=%d cnt=%d exp=%d L=%d j=%d q=%d bn=%d join=%d saveL=%d\n",tag,i,v,cnt[v],exp,L,g_j,g_q,g_bn,g_join,g_saveL);
      for(int k=0;k<6;k++){ int w=nbr[v][k]; int ip=inP[w]; int pp=0; for(int z2=h;z2<=t;z2++) if(buf[z2]==w) pp=1; fprintf(stderr,"   nb %d inP=%d inpath=%d\n",w,ip,pp);} exit(1);}
    if(i<t && !isadj(v,buf[i+1])){ fprintf(stderr,"ADJ %s i=%d\n",tag,i); fprintf(stderr,"   aL=%d bL=%d bAend=%d bBend=%d bUv=%d pos=%d h=%d\n",g_aL,g_bL,g_ba,g_bb,g_uv,i-h,h);
      exit(1);}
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
  gbudget = argc>4?atoi(argv[4]):300;
  long long STALL = argc>5?atoll(argv[5]):3000;
  rs = seed*0x9E3779B97F4A7C15ULL + 0x1234567ULL;
  if(!rs) rs=1;
  clock_t t0=clock();
  long long iters=0, improves=0, joins=0;

  while((double)(clock()-t0)/CLOCKS_PER_SEC < tl){
    memset(inP,0,sizeof inP); memset(cnt,0,sizeof cnt);
    h=t=N; h2=N; t2=N-1; nops=0;
    int v=rndint(N);
    buf[N]=v; addv(v);
    PMIN=0.85;
    grow_plain();
    int curL=t-h+1;
    if(curL>bestL){ bestL=curL; memcpy(bestPath,buf+h,sizeof(int)*curL); savebest(); improves++; }
    long long stall=0;
    while((double)(clock()-t0)/CLOCKS_PER_SEC < tl && stall < STALL){
      iters++;
      g_j=g_q=g_bn=-1;
      validate("pre");
      int L=t-h+1;
      if(L<6) break;
      memcpy(save, buf+h, sizeof(int)*L); saveL=L;
      nops=0;
      PMIN = 0.55+0.45*rndd();
      double r=rndd();
      int j,q,bn;
      if(r<0.30){
        /* plain: drop q from tail, grow */
        int maxk=L-2; if(maxk<1) maxk=1;
        int lim=(maxk<25)?maxk:25;
        q=1+rndint(lim); j=L-q;
        if(j<1){ q=L-1; j=1; }
        g_j=j; g_q=q; g_bn=0;
        bn=0;
      } else {
        int maxb=L-4; if(maxb<2) maxb=2;
        int limb=(maxb<L/2)?maxb:(L/2);
        if(limb<2) limb=2;
        bn=2+rndint(limb-1);
        if(bn>maxb) bn=maxb;
        int maxq=L-bn-2; if(maxq<1) maxq=1;
        int limq=(maxq<12)?maxq:12;
        q=1+rndint(limq);
        j=L-q-bn;
        if(j<2){ j=2; q=1; bn=L-3; }
        g_j=j; g_q=q; g_bn=bn;
      }
      /* set up A = save[0..j-1] */
      { int st=N-j/2; memcpy(buf+st, save, sizeof(int)*j); h=st; t=st+j-1; }
      /* B = save[j+q .. L-1] */
      h2=N; t2=N-1;
      for(int i=0;i<bn;i++) bbuf[N+i]=save[j+q+i];
      if(bn>0){ h2=N; t2=N+bn-1; }
      /* drop middle */
      for(int i=0;i<q;i++){ remv(save[j+i]); opT[nops]=4; opV[nops++]=save[j+i]; }
      gdepth=0; gnodes=0; blen1=-1; blen0=0; bd1=0; bd0=0; bkind=-1;
      dfs();
      /* pick best */
      int useJoin = (blen1>=blen0) && (bkind==1);
      g_join=useJoin; g_saveL=saveL;
      g_aL=t-h+1; g_bL=(t2>=h2)?(t2-h2+1):0; g_ba=bAend; g_bb=bBend; g_uv=bUv;
      int len = useJoin?blen1:blen0;
      /* replay ops */
      if(useJoin){
        for(int d=0;d<bd1;d++){ int u=bU1[d], f=bF1[d];
          if(f==0) buf[--h]=u; else if(f==1) buf[++t]=u; else if(f==2) bbuf[--h2]=u; else bbuf[++t2]=u;
          addv(u); opT[nops]=f; opV[nops++]=u; }
        /* build joined path */
        static int tmp[2*N]; int m=0;
        int aL=t-h+1, bL=t2-h2+1;
        if(bAend==1){
          for(int i=h;i<=t;i++) tmp[m++]=buf[i];
          tmp[m++]=bUv;
          if(bBend==0){ for(int i=h2;i<=t2;i++) tmp[m++]=bbuf[i]; }
          else { for(int i=t2;i>=h2;i--) tmp[m++]=bbuf[i]; }
        } else {
          if(bBend==0){ for(int i=t2;i>=h2;i--) tmp[m++]=bbuf[i]; }
          else { for(int i=h2;i<=t2;i++) tmp[m++]=bbuf[i]; }
          tmp[m++]=bUv;
          for(int i=h;i<=t;i++) tmp[m++]=buf[i];
        }
        { int st=N-m/2; memcpy(buf+st,tmp,sizeof(int)*m); h=st; t=st+m-1; }
        addv(bUv); opT[nops]=1; opV[nops++]=bUv;
        h2=N; t2=N-1;
        joins++;
        (void)aL; (void)bL;
      } else {
        for(int d=0;d<bd0;d++){ int u=bU0[d], f=bF0[d];
          if(f==0) buf[--h]=u; else if(f==1) buf[++t]=u; else if(f==2) bbuf[--h2]=u; else bbuf[++t2]=u;
          addv(u); opT[nops]=f; opV[nops++]=u; }
        for(int i=h2;i<=t2;i++){ remv(bbuf[i]); opT[nops]=4; opV[nops++]=bbuf[i]; }
        h2=N; t2=N-1;
        grow_plain();
      }
      validate("post");
      int newL=t-h+1;
      if(newL>bestL){ bestL=newL; memcpy(bestPath,buf+h,sizeof(int)*newL); savebest(); improves++; stall=0; }
      else stall++;
      if(newL>=saveL){ }
      else {
        for(int i=nops-1;i>=0;i--){
          int typ=opT[i], u=opV[i];
          if(typ<=3) remv(u); else addv(u);
        }
        { int st=N-saveL/2; memcpy(buf+st, save, sizeof(int)*saveL); h=st; t=st+saveL-1; }
        h2=N; t2=N-1;
      }
    }
  }
  fprintf(stderr,"best=%d improves=%lld iters=%lld joins=%lld\n",bestL,improves,iters,joins);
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
