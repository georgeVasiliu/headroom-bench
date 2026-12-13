#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#include <unistd.h>
#define NX 7
#define NY 8
#define NZ 9
#define N (NX*NY*NZ)
#define CAP (2*N+10)
int nb[N][6];
int pos[N], cnt[N];
int buf[CAP]; int L,R; // path is buf[L..R-1]
int best[N], bestlen=0; char outfile[256]="/work/best.txt";
int len;
static inline int idx(int x,int y,int z){return (x*NY+y)*NZ+z;}
static inline void coords(int v,int*c){int z=v%NZ; int t=v/NZ; int y=t%NY; int x=t/NY; c[0]=x;c[1]=y;c[2]=z;}
unsigned long long rngstate=88172645463325252ULL;
static inline unsigned long long xr(){rngstate^=rngstate<<13;rngstate^=rngstate>>7;rngstate^=rngstate<<17;return rngstate;}
static inline int rnd(int n){return (int)(xr()%(unsigned)n);}
void addback(int w){pos[w]=R;buf[R++]=w;for(int i=0;i<6;i++)cnt[nb[w][i]]++;len++;}
void addfront(int w){pos[w]=L-1;buf[--L]=w;for(int i=0;i<6;i++)cnt[nb[w][i]]++;len++;}
void remback(){int w=buf[--R];pos[w]=-1;for(int i=0;i<6;i++)cnt[nb[w][i]]--;len--;}
void remfront(){int w=buf[L++];pos[w]=-1;for(int i=0;i<6;i++)cnt[nb[w][i]]--;len--;}
void reset(){len=0;L=N+5;R=L;memset(pos,-1,sizeof(pos));memset(cnt,0,sizeof(cnt));}
void loadbest(){reset();for(int i=0;i<bestlen;i++)addback(best[i]);}
void savebest(){
  if(len>bestlen){bestlen=len;memcpy(best,buf+L,sizeof(int)*len);
    FILE*f=fopen(outfile,"w");for(int i=0;i<len;i++){int c[3];coords(buf[L+i],c);fprintf(f,"%d %d %d\n",c[0],c[1],c[2]);}fclose(f);
    fprintf(stderr,"best %d\n",bestlen);
  }
}
int candidates(int e,int*out){
  int k=0;
  for(int i=0;i<6;i++){int w=nb[e][i];if(pos[w]<0&&cnt[w]==1)out[k++]=w;}
  return k;
}
// count onward options for candidate w
int lookahead(int w){
  pos[w]=R;int sc=0;
  for(int t=0;t<6;t++){int u=nb[w][t];if(pos[u]<0&&cnt[u]==1)sc++;}
  pos[w]=-1;return sc;
}
int main(int argc,char**argv){
  for(int x=0;x<NX;x++)for(int y=0;y<NY;y++)for(int z=0;z<NZ;z++){
    int v=idx(x,y,z),k=0;
    nb[v][k++]=idx((x+1)%NX,y,z);nb[v][k++]=idx((x+NX-1)%NX,y,z);
    nb[v][k++]=idx(x,(y+1)%NY,z);nb[v][k++]=idx(x,(y+NY-1)%NY,z);
    nb[v][k++]=idx(x,y,(z+1)%NZ);nb[v][k++]=idx(x,y,(z+NZ-1)%NZ);
  }
  if(argc>3){strncpy(outfile,argv[3],255);}
  {FILE*f=fopen("/work/best.txt","r");int a,b,c;int t=0;while(fscanf(f,"%d %d %d",&a,&b,&c)==3){best[t++]=idx(a,b,c);}fclose(f);if(t>0){bestlen=t;fprintf(stderr,"loaded best %d\n",t);}}
  double secs = argc>1?atof(argv[1]):20.0;
  rngstate ^= (unsigned long long)time(NULL)*1000003ULL + (unsigned long long)getpid()*7919ULL;
  clock_t t0=clock();
  long long iters=0,kicks=0;
  int cand[6],cand2[6];
  // initial run
  reset();addback(rnd(N));
  while((double)(clock()-t0)/CLOCKS_PER_SEC<secs){
    iters++;
    int e0=buf[L], e1=buf[R-1];
    int k0=candidates(e0,cand);
    int k1=candidates(e1,cand2);
    if(k0==0&&k1==0){
      savebest();
      kicks++;
      // choose base: best often, current sometimes
      if(rnd(10)<7) loadbest();
      // kick: remove random amounts from both ends
      int total=len;
      int a = rnd(total>60?60:total); // front removal
      if(a>len-1)a=len-1;
      for(int i=0;i<a;i++)remfront();
      int b = rnd(len>60?60:len);
      if(b>len-1)b=len-1;
      for(int i=0;i<b;i++)remback();
      if(len==0){reset();addback(rnd(N));}
      continue;
    }
    int endsel;
    if(k0==0)endsel=1; else if(k1==0)endsel=0;
    else endsel = (k0<=k1)?0:1;
    if(k0&&k1&&rnd(8)==0)endsel^=1;
    int e = endsel?e1:e0;
    int*cc = endsel?cand2:cand;
    int kk = endsel?k1:k0;
    int w;
    if(kk==1) w=cc[0];
    else {
      int bestw=cc[0],bestscore=999;
      for(int j=0;j<kk;j++){
        int ww=cc[j];int sc=lookahead(ww);
        if(sc<bestscore){bestscore=sc;bestw=ww;}
      }
      if(rnd(5)==0) bestw=cc[rnd(kk)];
      w=bestw;
    }
    if(endsel)addback(w);else addfront(w);
  }
  savebest();
  fprintf(stderr,"iters %lld kicks %lld best %d\n",iters,kicks,bestlen);
  return 0;
}
