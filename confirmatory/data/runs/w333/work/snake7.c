#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <time.h>

#define NX 7
#define NY 8
#define NZ 9
#define N (NX*NY*NZ)
#define CAP (2*N+16)

int nbr[N][6];
int buf[CAP], lo, hi;
char inpath[N];
unsigned char cnt[N];
int bestpath[N], bestlen=0;
char *outfile;
clock_t T0;

static inline int vidx(int x,int y,int z){ return (x*NY+y)*NZ+z; }
static inline void getcoords(int v,int*c){ c[0]=v/(NY*NZ); c[1]=(v/NZ)%NY; c[2]=v%NZ; }

unsigned long long rngstate=88172645463325252ULL;
static inline unsigned long long rnd(){ rngstate^=rngstate<<13; rngstate^=rngstate>>7; rngstate^=rngstate<<17; return rngstate;}
static inline int rndint(int n){ return (int)(rnd()%(unsigned long long)n); }

void build(void){
  int c[3],d[3],dims[3]={NX,NY,NZ};
  for(int v=0;v<N;v++){
    getcoords(v,c); int k=0;
    for(int a=0;a<3;a++) for(int s=-1;s<=1;s+=2){
      d[0]=c[0];d[1]=c[1];d[2]=c[2];
      d[a]=(d[a]+s+dims[a])%dims[a];
      nbr[v][k++]=vidx(d[0],d[1],d[2]);
    }
  }
}
static inline int plen(void){ return hi-lo; }
void savebest(void){
  FILE*f=fopen(outfile,"w");
  for(int i=0;i<bestlen;i++){int c[3];getcoords(bestpath[i],c);fprintf(f,"%d %d %d\n",c[0],c[1],c[2]);}
  fclose(f);
}
void set_best(void){
  bestlen=plen(); for(int i=0;i<bestlen;i++) bestpath[i]=buf[lo+i];
  savebest();
  fprintf(stderr,"t=%.2f best=%d\n",(double)(clock()-T0)/CLOCKS_PER_SEC,bestlen);
}
static inline void addhead(int u){ inpath[u]=1; buf[--lo]=u; for(int i=0;i<6;i++) cnt[nbr[u][i]]++; }
static inline void addtail(int u){ inpath[u]=1; buf[hi]=u; hi++; for(int i=0;i<6;i++) cnt[nbr[u][i]]++; }
static inline void rmhead(void){ int u=buf[lo++]; inpath[u]=0; for(int i=0;i<6;i++) cnt[nbr[u][i]]--; }
static inline void rmtail(void){ int u=buf[--hi]; inpath[u]=0; for(int i=0;i<6;i++) cnt[nbr[u][i]]--; }
static inline void recenter(void){
  if(lo<4 || hi>CAP-4){ int m=plen(); int nl=(CAP-m)/2; memmove(buf+nl, buf+lo, sizeof(int)*m); lo=nl; hi=nl+m; }
}
static inline int score(int u){
  int s=0;
  for(int i=0;i<6;i++){int w=nbr[u][i]; if(!inpath[w]&&cnt[w]==1) s++;}
  return s;
}
/* DFS re-extension */
int budget;
int dlb; int dlbpath[N];
void dsave(void){ int m=plen(); memcpy(dlbpath,buf+lo,sizeof(int)*m); dlb=m; }
void dfs(void){
  if(--budget<=0) return;
  int m=plen();
  if(m>dlb){ dlb=m; dsave(); }
  int mu[14], ms[14], msc[14], nc=0;
  for(int side=0;side<2;side++){
    int endv = side? buf[hi-1] : buf[lo];
    for(int i=0;i<6;i++){
      int u=nbr[endv][i];
      if(inpath[u]||cnt[u]!=1) continue;
      mu[nc]=u; ms[nc]=side; msc[nc]=score(u); nc++;
    }
  }
  for(int i=1;i<nc;i++){ int a=mu[i],b=ms[i],c=msc[i],j=i-1;
    while(j>=0&&msc[j]>c){ mu[j+1]=mu[j];ms[j+1]=ms[j];msc[j+1]=msc[j];j--; }
    mu[j+1]=a;ms[j+1]=b;msc[j+1]=c; }
  if(nc>1 && (rndint(100)<25)){ int i=rndint(nc-1); int t=mu[i];mu[i]=mu[i+1];mu[i+1]=t; t=ms[i];ms[i]=ms[i+1];ms[i+1]=t; t=msc[i];msc[i]=msc[i+1];msc[i+1]=t; }
  for(int i=0;i<nc;i++){
    int u=mu[i];
    if(ms[i]) addtail(u); else addhead(u);
    dfs();
    if(ms[i]) rmtail(); else rmhead();
    if(budget<=0) return;
  }
}
void restore_dlb(void){
  lo=hi=CAP/2; memcpy(buf+lo,dlbpath,sizeof(int)*dlb); hi=lo+dlb;
  memset(inpath,0,N); memset(cnt,0,N);
  for(int i=0;i<dlb;i++){ int u=buf[lo+i]; inpath[u]=1; for(int j=0;j<6;j++) cnt[nbr[u][j]]++; }
}
void load_best(void){
  memset(inpath,0,N); memset(cnt,0,N); lo=hi=CAP/2;
  for(int i=0;i<bestlen;i++){ int u=bestpath[i]; buf[hi++]=u; inpath[u]=1; for(int j=0;j<6;j++) cnt[nbr[u][j]]++; }
}
void init_from(int v){ memset(inpath,0,N); memset(cnt,0,N); lo=hi=CAP/2; addtail(v); }
void load_seed(const char*path){
  FILE*f=fopen(path,"r"); if(!f) return; int a,b,c; int n=0;
  while(fscanf(f,"%d %d %d",&a,&b,&c)==3){ bestpath[n++]=vidx(a,b,c); }
  fclose(f); bestlen=n; fprintf(stderr,"seed %d\n",bestlen);
}
int main(int argc,char**argv){
  double timelimit = argc>1? atof(argv[1]) : 10.0;
  unsigned long long seed = argc>2? strtoull(argv[2],0,10) : 1;
  outfile = argc>3? argv[3] : "/work/best.txt";
  const char* seedfile = argc>4? argv[4] : "";
  rngstate = seed*2654435761ULL+88172645463325252ULL; if(!rngstate) rngstate=1;
  build();
  T0=clock();
  if(seedfile[0]) load_seed(seedfile);
  for(int s=0;s<20;s++){ init_from(rndint(N)); budget=30000; dlb=0; dfs(); restore_dlb(); if(plen()>bestlen) set_best(); }
  long long totalit=0;
  int Kmax=5, sinceimp=0;
  while(1){
    double el=(double)(clock()-T0)/CLOCKS_PER_SEC;
    if(el>timelimit) break;
    if(rndint(8)==0) init_from(rndint(N)); else load_best();
    budget=40000; dlb=0; dfs(); restore_dlb();
    if(plen()>bestlen) set_best();
    for(int it=0; it<3000; it++){
      if((it&31)==0){ double e2=(double)(clock()-T0)/CLOCKS_PER_SEC; if(e2>timelimit) break; }
      int k=1+rndint(Kmax);
      int which=rndint(2);
      int L=plen();
      if(L<2){ load_best(); L=plen(); if(L<2){ init_from(rndint(N)); L=1; } }
      if(k>=L) k=L-1;
      if(k<1) k=1;
      if(L-k<1) k=L-1;
      if(which){ for(int i=0;i<k;i++) rmtail(); } else { for(int i=0;i<k;i++) rmhead(); }
      if(rndint(10)==0){ int k2=1+rndint(Kmax); int w2=rndint(2); int L2=plen();
        if(k2>=L2) k2=L2-1; if(k2<1) k2=1; if(L2-k2<1) k2=L2-1;
        if(w2){ for(int i=0;i<k2;i++) rmtail(); } else { for(int i=0;i<k2;i++) rmhead(); } }
      dlb=plen(); dsave();
      int b = (rndint(5)==0)? (20000+rndint(80000)) : (300+rndint(6000));
      budget = b;
      dfs();
      restore_dlb();
      if(plen()<bestlen-3) load_best();
      totalit++;
      if(plen()>bestlen){ set_best(); sinceimp=0; Kmax=4+rndint(10); }
      else { sinceimp++;
        if(sinceimp>150){ load_best(); sinceimp=0; Kmax=4+rndint(40); }
        else if(sinceimp%25==0) Kmax=3+rndint(25);
      }
    }
  }
  fprintf(stderr,"best %d totalit %lld\n",bestlen,totalit);
  return 0;
}
