#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>
typedef unsigned __int128 bs;
#define N 77
bs adj[N], cur[N], best[N];
int ne, cne, bestne, MODE=0;
static inline int okpair(int u,int v){ if(MODE==1) return ((u<38)!=(v<38)); return 1; }
/* count conflicts (paths len3 -> C4, len4 -> C5) ignoring actual path extraction; return -1 style */
static inline int addable(int u,int v){
  bs A=adj[u], B=adj[v];
  for(int w=0;w<2;w++){ unsigned long long m=(unsigned long long)(A>>(64*w));
    while(m){ int x=64*w+__builtin_ctzll(m); m&=m-1;
      bs Nx=adj[x];
      if(Nx&B) return 0;
      bs T=Nx&~((bs)1<<u);
      for(int w2=0;w2<2;w2++){ unsigned long long m2=(unsigned long long)(T>>(64*w2));
        while(m2){ int y=64*w2+__builtin_ctzll(m2); m2&=m2-1;
          if((adj[y]&B&~((bs)1<<x))!=0) return 0; } } } }
  return 1; }
static inline int nconf(int u,int v,int cap){
  int c=0; bs A=adj[u], B=adj[v];
  for(int w=0;w<2;w++){ unsigned long long m=(unsigned long long)(A>>(64*w));
    while(m){ int x=64*w+__builtin_ctzll(m); m&=m-1;
      bs Nx=adj[x]; bs I=Nx&B;
      if(I){ c++; if(c>cap) return c; }
      bs T=Nx&~((bs)1<<u);
      for(int w2=0;w2<2;w2++){ unsigned long long m2=(unsigned long long)(T>>(64*w2));
        while(m2){ int y=64*w2+__builtin_ctzll(m2); m2&=m2-1;
          if(adj[y]&B&~((bs)1<<x)){ c++; if(c>cap) return c; } } } } }
  return c; }
static inline int conflict(int u,int v,int*pe,int*np){
  bs A=adj[u],B=adj[v];
  for(int w=0;w<2;w++){ unsigned long long m=(unsigned long long)(A>>(64*w));
    while(m){ int x=64*w+__builtin_ctzll(m); m&=m-1;
      bs Nx=adj[x]; bs I=Nx&B;
      if(I){ int y=0; for(int w2=0;w2<2;w2++){ unsigned long long mm=(unsigned long long)(I>>(64*w2)); if(mm){ y=64*w2+__builtin_ctzll(mm); break;} }
        pe[0]=u;pe[1]=x;pe[2]=y;pe[3]=v; *np=4; return 1; }
      bs T=Nx&~((bs)1<<u);
      for(int w2=0;w2<2;w2++){ unsigned long long m2=(unsigned long long)(T>>(64*w2));
        while(m2){ int y=64*w2+__builtin_ctzll(m2); m2&=m2-1;
          bs Z=adj[y]&B&~((bs)1<<x);
          if(Z){ int z=0; for(int w3=0;w3<2;w3++){ unsigned long long mm=(unsigned long long)(Z>>(64*w3)); if(mm){ z=64*w3+__builtin_ctzll(mm); break;} }
            pe[0]=u;pe[1]=x;pe[2]=y;pe[3]=z;pe[4]=v; *np=5; return 2; } } } } }
  *np=0; return 0; }
static inline void add_edge(int u,int v){ adj[u]|=((bs)1<<v); adj[v]|=((bs)1<<u); ne++; }
static inline void del_edge(int u,int v){ adj[u]&=~((bs)1<<v); adj[v]&=~((bs)1<<u); ne--; }
void collect(int *a,int *b,int *cnt){ int c=0;
  for(int i=0;i<N;i++){ bs m=adj[i] & ~((((bs)1)<<(i+1))-1);
    for(int w=0;w<2;w++){ unsigned long long mm=(unsigned long long)(m>>(64*w)); while(mm){int j=64*w+__builtin_ctzll(mm); mm&=mm-1; a[c]=i; b[c]=j; c++;} } }
  *cnt=c; }
void save(const char*fn){ FILE*f=fopen(fn,"w"); int a[3000],b[3000],c; collect(a,b,&c); for(int i=0;i<c;i++) fprintf(f,"%d %d\n",a[i],b[i]); fclose(f);}
double now(){ struct timespec t; clock_gettime(CLOCK_MONOTONIC,&t); return t.tv_sec+1e-9*t.tv_nsec; }
static unsigned long long rs=88172645463325252ULL;
static inline unsigned long long rnd(){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline double rd01(){ return (rnd()>>11)*(1.0/9007199254740992.0); }
int pl[N*N/2+8][2]; int npl=0;
void shuf(){ for(int i=npl-1;i>0;i--){ int r=rnd()%(i+1); int a=pl[i][0],b=pl[i][1]; pl[i][0]=pl[r][0];pl[i][1]=pl[r][1];pl[r][0]=a;pl[r][1]=b; } }
void fill(){ int ch=1; while(ch){ ch=0; shuf();
    for(int i=0;i<npl;i++){ int u=pl[i][0],v=pl[i][1]; if((adj[u]>>v)&1) continue; if(addable(u,v)){ add_edge(u,v); ch=1; } } } }
void load(const char*fn){ FILE*f=fopen(fn,"r"); int u,v; memset(adj,0,sizeof(adj)); ne=0; while(fscanf(f,"%d %d",&u,&v)==2) add_edge(u,v); fclose(f); }
int main(int argc,char**argv){
  double tl=atof(argv[1]); const char*fn=argv[2]; MODE=atoi(argv[3]); if(argc>4) rs=strtoull(argv[4],0,10);
  const char*init=argc>5?argv[5]:0;
  npl=0; for(int i=0;i<N;i++) for(int j=i+1;j<N;j++){ if(!okpair(i,j))continue; pl[npl][0]=i;pl[npl][1]=j;npl++; }
  double t0=now(); long it=0;
  memset(cur,0,sizeof(cur)); memset(best,0,sizeof(best)); cne=bestne=0;
  if(init){ load(init); cne=ne; memcpy(cur,adj,sizeof(adj)); if(ne>0){ fill(); cne=ne; memcpy(cur,adj,sizeof(adj)); bestne=ne; memcpy(best,adj,sizeof(adj)); } }
  else { /* start: greedy from empty */ fill(); cne=ne; memcpy(cur,adj,sizeof(adj)); bestne=ne; memcpy(best,adj,sizeof(adj)); save(fn); }
  int since=0;
  while(now()-t0<tl){ it++;
    memcpy(adj,cur,sizeof(cur)); ne=cne;
    int mv=rnd()%100;
    if(mv<15){ /* restart from best */
      memcpy(adj,best,sizeof(best)); ne=bestne; }
    if(mv<35){ int R=1+rnd()%6; int a[3000],b[3000],c;
      for(int k=0;k<R;k++){ collect(a,b,&c); if(!c)break; int q=rnd()%c; del_edge(a[q],b[q]); } }
    else if(mv<45){ int w=rnd()%N; bs m=adj[w]; for(int t=0;t<2;t++){ unsigned long long mm=(unsigned long long)(m>>(64*t)); while(mm){int y=64*t+__builtin_ctzll(mm); mm&=mm-1; del_edge(w,y);} } }
    else { /* forced add with repair; sample few candidates pick min conflicts */
      int bu=-1,bv=-1,bc=999;
      for(int s=0;s<4;s++){ int q=rnd()%npl; int u=pl[q][0],v=pl[q][1]; if((adj[u]>>v)&1) continue;
        int c=nconf(u,v,bc-1); if(c<bc){bc=c;bu=u;bv=v;} }
      if(bu>=0){ int pe[6],np,guard=0;
        while(conflict(bu,bv,pe,&np)&&guard++<25){ int L=np-1; int pick=1+rnd()%(L-1); del_edge(pe[pick],pe[pick+1]); }
        if(guard<25) add_edge(bu,bv); }
    }
    fill();
    double T=0.7;
    int d=ne-cne;
    if(d>=0 || rd01()<exp(d/T)){ memcpy(cur,adj,sizeof(adj)); cne=ne; }
    if(ne>bestne){ bestne=ne; memcpy(best,adj,sizeof(adj)); save(fn); fprintf(stderr,"%d it%ld t%.1f\n",bestne,it,now()-t0); }
  }
  memcpy(adj,best,sizeof(best)); ne=bestne; save(fn); fprintf(stderr,"it=%ld best=%d\n",it,bestne); printf("SCORE %d\n",bestne); return 0; }
