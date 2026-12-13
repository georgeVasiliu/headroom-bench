#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#define NX 7
#define NY 8
#define NZ 9
#define N (NX*NY*NZ)
#define STRIDE 512
#define B 1000003ULL

static int adj[N][6];
static int pos[N];
static int K;
static unsigned short *cur, *nxt;
static int *curlen, *nxtlen;
static unsigned long long *curhf, *curhr, *nxthf, *nxthr;
static int *chS; static unsigned short *chV; static unsigned char *chSide; static int *chScore; static int chCount;
static unsigned long long *chHash; static unsigned char *chRev;
static int *bstart, *bcnt, *order;
static int bestm=0;
static double t0, TL=1000;
static unsigned long long rs=88172645463325252ULL;
static unsigned long long Bpow[STRIDE];
static inline unsigned long long xr(){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static double now(){ struct timespec ts; clock_gettime(CLOCK_MONOTONIC,&ts); return ts.tv_sec+1e-9*ts.tv_nsec; }
#define HS (1<<22)
static unsigned long long *hkey; static int *hgen; static int hcur=1;

static void build(void){
  for(int x=0;x<NX;x++)for(int y=0;y<NY;y++)for(int z=0;z<NZ;z++){
    int v=(x*NY+y)*NZ+z; int c=0;
    adj[v][c++]=(((x+1)%NX)*NY+y)*NZ+z;
    adj[v][c++]=(((x+NX-1)%NX)*NY+y)*NZ+z;
    adj[v][c++]=(x*NY+(y+1)%NY)*NZ+z;
    adj[v][c++]=(x*NY+(y+NY-1)%NY)*NZ+z;
    adj[v][c++]=(x*NY+y)*NZ+(z+1)%NZ;
    adj[v][c++]=(x*NY+y)*NZ+(z+NZ-1)%NZ;
  }
}
static inline int okadd(int w,int e){
  for(int i=0;i<6;i++){int u=adj[w][i]; if(pos[u]>=0 && u!=e) return 0;}
  return 1;
}
static void savepath(const unsigned short* p,int m){
  if(m<=bestm) return;
  bestm=m;
  FILE* f=fopen("/work/dev/beam2_best.txt.tmp","w");
  for(int i=0;i<m;i++){int v=p[i]; int z=v%NZ; int t=v/NZ; int y=t%NY; int x=t/NY; fprintf(f,"%d %d %d\n",x,y,z);}
  fclose(f); rename("/work/dev/beam2_best.txt.tmp","/work/dev/beam2_best.txt");
  fprintf(stderr,"%.2f len=%d\n",now()-t0,m);
}
static int dedup(unsigned long long h){
  unsigned idx=(unsigned)(h & (HS-1));
  for(int k=0;k<16;k++){
    unsigned j=(idx+k)&(HS-1);
    if(hgen[j]!=hcur){ hgen[j]=hcur; hkey[j]=h; return 1; }
    if(hkey[j]==h) return 0;
  }
  return 1;
}
static unsigned short tmpbuf[STRIDE];
static void emit(int s,int w,int side,int m){
  unsigned short* base=cur+(size_t)s*STRIDE; int len=curlen[s];
  if(side==0){ tmpbuf[0]=w; memcpy(tmpbuf+1,base,(size_t)len*2); }
  else { memcpy(tmpbuf,base,(size_t)len*2); tmpbuf[len]=w; }
  savepath(tmpbuf,m);
}
int main(int argc,char**argv){
  TL = argc>1?atof(argv[1]):30.0;
  K = argc>2?atoi(argv[2]):20000;
  int dith = argc>3?atoi(argv[3]):0;
  if(argc>4) rs = strtoull(argv[4],0,10)*2654435761ULL+7;
  build();
  { FILE* f=fopen("/work/dev/beam2_best.txt","r"); if(f){ int c=0,ch; while((ch=fgetc(f))!=EOF) if(ch=='\n') c++; fclose(f); bestm=c; } }
  Bpow[0]=1; for(int i=1;i<STRIDE;i++) Bpow[i]=Bpow[i-1]*B;
  cur=malloc((size_t)K*STRIDE*2); nxt=malloc((size_t)K*STRIDE*2);
  curlen=malloc((size_t)K*4); nxtlen=malloc((size_t)K*4);
  curhf=malloc((size_t)K*8); curhr=malloc((size_t)K*8);
  nxthf=malloc((size_t)K*8); nxthr=malloc((size_t)K*8);
  chS=malloc((size_t)K*12*4); chV=malloc((size_t)K*12*2); chSide=malloc((size_t)K*12); chScore=malloc((size_t)K*12*4);
  chHash=malloc((size_t)K*12*8); chRev=malloc((size_t)K*12);
  bstart=malloc(64*4); bcnt=malloc(64*4); order=malloc((size_t)K*12*4);
  hkey=malloc((size_t)HS*8); hgen=calloc(HS,4);
  for(int i=0;i<N;i++) pos[i]=-1;
  int nstates=N;
  for(int i=0;i<nstates;i++){ cur[(size_t)i*STRIDE]=i; curlen[i]=1; curhf[i]=i; curhr[i]=i; }
  t0=now();
  int NB=64;
  int pass=0;
  while(nstates>0){
    if(curlen[0]>bestm) savepath(cur,curlen[0]);
    if(now()-t0>TL) break;
    chCount=0;
    for(int s=0;s<nstates;s++){
      unsigned short* base=cur+(size_t)s*STRIDE; int len=curlen[s];
      for(int i=0;i<len;i++) pos[base[i]]=i;
      int e0=base[0], e1=base[len-1];
      for(int side=0;side<2;side++){
        int e = side?e1:e0;
        for(int j=0;j<6;j++){
          int w=adj[e][j];
          if(pos[w]>=0) continue;
          if(!okadd(w,e)) continue;
          pos[w]=len;
          int sc=0;
          for(int q=0;q<6;q++){int u=adj[w][q]; if(pos[u]<0 && okadd(u,w)) sc++;}
          for(int q=0;q<6;q++){int u=adj[e][q]; if(pos[u]<0 && okadd(u,e)) sc++;}
          pos[w]=-1;
          if(sc==0){ if(len+1>bestm) emit(s,w,side,len+1); continue; }
          unsigned long long hf,hr; int first,last;
          if(side==1){ hf=curhf[s]*B+w; hr=(unsigned long long)w*Bpow[len]+curhr[s]; first=base[0]; last=w; }
          else { hf=(unsigned long long)w*Bpow[len]+curhf[s]; hr=curhr[s]*B+w; first=w; last=base[len-1]; }
          int rev = (first>last);
          chS[chCount]=s; chV[chCount]=w; chSide[chCount]=side; chScore[chCount]=sc;
          chHash[chCount]= rev?hr:hf; chRev[chCount]=(unsigned char)rev;
          chCount++;
        }
      }
      for(int i=0;i<len;i++) pos[base[i]]=-1;
    }
    if(chCount==0){ fprintf(stderr,"exhausted at %d\n",curlen[0]); break; }
    for(int i=0;i<NB;i++) bcnt[i]=0;
    for(int i=0;i<chCount;i++){ int b=chScore[i]; if(dith){ int d=(int)(xr()%(unsigned long long)(2*dith+1))-dith; b+=d; } if(b<0)b=0; if(b>=NB)b=NB-1; bcnt[b]++; }
    { int acc=0; for(int i=0;i<NB;i++){ bstart[i]=acc; acc+=bcnt[i]; }
      int *fill=malloc((size_t)NB*4); for(int i=0;i<NB;i++) fill[i]=bstart[i];
      for(int i=0;i<chCount;i++){ int b=chScore[i]; if(dith){ int d=(int)(xr()%(unsigned long long)(2*dith+1))-dith; b+=d; } if(b<0)b=0; if(b>=NB)b=NB-1; order[fill[b]++]=i; }
      free(fill); }
    for(int b=0;b<NB;b++){ int st=bstart[b], en=st+bcnt[b];
      for(int i=en-1;i>st;i--){ int j=st+(int)(xr()%(unsigned long long)(i-st+1)); int t=order[i];order[i]=order[j];order[j]=t; } }
    hcur++;
    int take=0;
    for(int t=0;t<chCount && take<K;t++){
      int ci=order[t];
      if(!dedup(chHash[ci])) continue;
      int s=chS[ci]; int w=chV[ci]; int side=chSide[ci]; int rev=chRev[ci];
      unsigned short* base=cur+(size_t)s*STRIDE; int len=curlen[s];
      unsigned short* dst=nxt+(size_t)take*STRIDE;
      if(!rev){
        if(side==0){ dst[0]=w; memcpy(dst+1,base,(size_t)len*2); }
        else { memcpy(dst,base,(size_t)len*2); dst[len]=w; }
      } else {
        if(side==0){ // forward was w+base -> reversed = rev(base)+w
          for(int i=0;i<len;i++) dst[i]=base[len-1-i]; dst[len]=w; }
        else { // forward was base+w -> reversed = w+rev(base)
          dst[0]=w; for(int i=0;i<len;i++) dst[i+1]=base[len-1-i]; }
      }
      nxthf[take]=chHash[ci];
      // compute the other hash
      {
        unsigned long long hf,hr; int m=len+1;
        if(side==1){ hf=curhf[s]*B+w; hr=(unsigned long long)w*Bpow[len]+curhr[s]; }
        else { hf=(unsigned long long)w*Bpow[len]+curhf[s]; hr=curhr[s]*B+w; }
        nxthf[take]= rev?hr:hf; nxthr[take]= rev?hf:hr;
      }
      nxtlen[take]=len+1;
      take++;
    }
    unsigned short* sw=cur; cur=nxt; nxt=sw;
    int* si=curlen; curlen=nxtlen; nxtlen=si;
    unsigned long long* sh=curhf; curhf=nxthf; nxthf=sh;
    sh=curhr; curhr=nxthr; nxthr=sh;
    nstates=take; pass++;
  }
  if(nstates>0 && curlen[0]>bestm) savepath(cur,curlen[0]);
  fprintf(stderr,"final best=%d pass=%d time=%.1f\n",bestm,pass,now()-t0);
  return 0;
}
