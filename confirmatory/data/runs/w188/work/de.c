#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#define NX 7
#define NY 8
#define NZ 9
#define NV (NX*NY*NZ)
int nb[NV][6];
int cnt[NV];
char inpath[NV];
int buf[2*NV+4], lo, hi;
int best[NV], bestlen=0;
int freeCount;
const char*outf;
static inline int vid(int x,int y,int z){return (x*NY+y)*NZ+z;}
unsigned long long rngstate=88172645463325252ULL;
static inline unsigned long long rnd(){rngstate^=rngstate<<13;rngstate^=rngstate>>7;rngstate^=rngstate<<17;return rngstate;}
static inline void addv(int v){
  if(cnt[v]==0) freeCount--;
  inpath[v]=1;
  for(int i=0;i<6;i++){int u=nb[v][i]; if(cnt[u]==0) freeCount--; cnt[u]++;}
}
static inline void remv(int v){
  inpath[v]=0;
  for(int i=0;i<6;i++){int u=nb[v][i]; cnt[u]--; if(cnt[u]==0) freeCount++;}
  if(cnt[v]==0) freeCount++;
}
static inline int fcount(int w){
  int c=0;
  for(int i=0;i<6;i++){int u=nb[w][i]; if(!inpath[u]&&cnt[u]==0) c++;}
  return c;
}
static void save(void){
  FILE*f=fopen(outf,"w");
  for(int i=lo;i<=hi;i++){int v=buf[i];fprintf(f,"%d %d %d\n",v/NY/NZ,(v/NZ)%NY,v%NZ);}
  fclose(f);
}
int main(int argc,char**argv){
  double tlimit=atof(argv[1]);
  if(argc>2) rngstate=(unsigned long long)atoll(argv[2])*2654435761ULL+12345;
  outf=argv[3];
  for(int x=0;x<NX;x++)for(int y=0;y<NY;y++)for(int z=0;z<NZ;z++){
    int v=vid(x,y,z),k=0;
    nb[v][k++]=vid((x+1)%NX,y,z); nb[v][k++]=vid((x+NX-1)%NX,y,z);
    nb[v][k++]=vid(x,(y+1)%NY,z); nb[v][k++]=vid(x,(y+NY-1)%NY,z);
    nb[v][k++]=vid(x,y,(z+1)%NZ); nb[v][k++]=vid(x,y,(z+NZ-1)%NZ);
  }
  clock_t t0=clock();
  long long runs=0;
  while((double)(clock()-t0)/CLOCKS_PER_SEC<tlimit){
    memset(cnt,0,sizeof(cnt)); memset(inpath,0,sizeof(inpath)); freeCount=NV;
    lo=NV+1; hi=NV;  /* empty */
    int s=(int)(rnd()%(unsigned)NV);
    buf[++hi]=s; addv(s);
    while(1){
      int len=hi-lo+1;
      if(len>bestlen){bestlen=len;memcpy(best,buf+lo,sizeof(int)*len);save();}
      int cf[6],cb[6],nf=0,nb2=0;
      int fv=buf[lo], bv=buf[hi];
      for(int i=0;i<6;i++){int w=nb[fv][i]; if(!inpath[w]&&cnt[w]==1)cf[nf++]=w;}
      for(int i=0;i<6;i++){int w=nb[bv][i]; if(!inpath[w]&&cnt[w]==1)cb[nb2++]=w;}
      if(nf==0&&nb2==0)break;
      int useFront;
      if(nf==0)useFront=0; else if(nb2==0)useFront=1; else useFront=(nf<=nb2);
      int k = useFront?nf:nb2; int*cands=useFront?cf:cb;
      int bs=99,bw=-1,nbw=0,sel[6];
      for(int i=0;i<k;i++){int sc=fcount(cands[i]); if(sc<bs){bs=sc;bw=cands[i];nbw=1;sel[0]=cands[i];} else if(sc==bs){sel[nbw++]=cands[i];}}
      if(nbw>1) bw=sel[rnd()%nbw];
      if(useFront){ buf[--lo]=bw; addv(bw);} else {buf[++hi]=bw; addv(bw);}
    }
    runs++;
  }
  fprintf(stderr,"best=%d runs=%lld time=%.2f\n",bestlen,runs,(double)(clock()-t0)/CLOCKS_PER_SEC);
  return 0;
}
