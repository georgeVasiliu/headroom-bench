#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#include <math.h>
#define A7 7
#define B8 8
#define M 56
#define NZ 9
static int adj2[M][4];
static int L9[NZ][M], len9[NZ];
static int bestlay[NZ][M], bestlen9[NZ], besttot;
static int avail[M], placed[M], acnt[M];
static unsigned long long rs=88172645463325252ULL;
static inline unsigned long long rnd(){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline int rndn(int n){ return (int)(rnd()%(unsigned long long)n); }

static void build2d(int s,int*prev,int cap,int*out,int*outlen){
  for(int i=0;i<M;i++){avail[i]=1;placed[i]=0;acnt[i]=0;}
  for(int i=0;i<M;i++) if(prev[i]) avail[i]=0;
  avail[s]=1;
  out[0]=s; outlen[0]=1; placed[s]=1;
  for(int k=0;k<4;k++) acnt[adj2[s][k]]++;
  int u=s;
  while(outlen[0]<cap){
    int c[4],nc=0;
    for(int k=0;k<4;k++){int v=adj2[u][k]; if(avail[v]&&!placed[v]&&acnt[v]==1) c[nc++]=v;}
    if(!nc) break;
    int v=c[rndn(nc)];
    out[outlen[0]++]=v; placed[v]=1;
    for(int k=0;k<4;k++) acnt[adj2[v][k]]++;
    u=v;
  }
}
static void writeout(const char*fn){
  FILE*f=fopen(fn,"w");
  for(int z=0;z<NZ;z++) for(int i=0;i<bestlen9[z];i++){
    int v=bestlay[z][i]; fprintf(f,"%d %d %d\n",v/B8,v%B8,z);
  }
  fclose(f);
}
int main(int argc,char**argv){
  double tlim=argc>1?atof(argv[1]):5.0;
  int cap=argc>2?atoi(argv[2]):28;
  const char*outfn=argc>3?argv[3]:"lay.txt";
  for(int x=0;x<A7;x++)for(int y=0;y<B8;y++){int v=x*B8+y;
    adj2[v][0]=((x+1)%A7)*B8+y; adj2[v][1]=((x+A7-1)%A7)*B8+y;
    adj2[v][2]=x*B8+(y+1)%B8; adj2[v][3]=x*B8+(y+B8-1)%B8;}
  rs^=(unsigned long long)time(NULL)*2654435761ULL;
  clock_t t0=clock(); besttot=0;
  long long tries=0;
  int prev[M],tmp[M],tmplen;
  while(1){
    double el=(double)(clock()-t0)/CLOCKS_PER_SEC; if(el>tlim) break;
    tries++;
    int start=rndn(M);
    int ok=1, tot=0;
    for(int z=0;z<NZ;z++){
      memset(prev,0,sizeof(prev));
      if(z==0){ for(int i=0;i<len9[NZ-1];i++) prev[L9[NZ-1][i]]=1; }
      else { for(int i=0;i<len9[z-1];i++) prev[L9[z-1][i]]=1; }
      int s = (z==0)? start : L9[z-1][len9[z-1]-1];
      build2d(s,prev,cap,tmp,&tmplen);
      len9[z]=tmplen;
      memcpy(L9[z],tmp,sizeof(int)*tmplen);
      tot+=tmplen;
    }
    if(tot>besttot){
      besttot=tot;
      for(int z=0;z<NZ;z++){bestlen9[z]=len9[z];memcpy(bestlay[z],L9[z],sizeof(int)*len9[z]);}
      writeout(outfn);
    }
  }
  fprintf(stderr,"tries=%lld best=%d\n",tries,besttot);
  for(int z=0;z<NZ;z++) fprintf(stderr,"layer %d len %d\n",z,bestlen9[z]);
  writeout(outfn);
  printf("%d\n",besttot);
  return 0;
}
