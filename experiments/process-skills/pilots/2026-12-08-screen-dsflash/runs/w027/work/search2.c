#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
typedef unsigned __int128 bs;
#define N 77
bs adj[N];
int ne, MODE=0; /*0=general,1=bipartite parts 0..37 / 38..76*/
int eu[3000],ev[3000];
static inline int okpair(int u,int v){ if(MODE==1) return ((u<38)!=(v<38)); return 1; }
static inline int pc(bs x){return __builtin_popcountll((unsigned long long)x)+__builtin_popcountll((unsigned long long)(x>>64));}
/* return 0 if addable; else 1 and sets path edges in pe[3 or 4] */
static inline int conflict(int u,int v,int*pe,int*np){
  bs A=adj[u],B=adj[v];
  for(int w=0;w<2;w++){ unsigned long long m=(unsigned long long)(A>>(64*w));
    while(m){ int x=64*w+__builtin_ctzll(m); m&=m-1;
      bs Nx=adj[x];
      if(Nx&B){ int y=0;
        for(int w2=0;w2<2;w2++){ unsigned long long m2=(unsigned long long)((Nx&B)>>(64*w2)); if(m2){ y=64*w2+__builtin_ctzll(m2); break; } }
        pe[0]=u;pe[1]=x;pe[2]=y;pe[3]=v; *np=4; return 1; }
      bs T=Nx&~((bs)1<<u);
      for(int w2=0;w2<2;w2++){ unsigned long long m2=(unsigned long long)(T>>(64*w2));
        while(m2){ int y=64*w2+__builtin_ctzll(m2); m2&=m2-1;
          bs Z=adj[y]&B&~((bs)1<<x);
          if(Z){ int z=0;
            for(int w3=0;w3<2;w3++){ unsigned long long m3=(unsigned long long)(Z>>(64*w3)); if(m3){ z=64*w3+__builtin_ctzll(m3); break; } }
            pe[0]=u;pe[1]=x;pe[2]=y;pe[3]=z;pe[4]=v; *np=5; return 2; }
        } }
    } }
  *np=0; return 0;
}
static inline int addable_fast(int u,int v){ int pe[6],np; return conflict(u,v,pe,&np)==0; }
static inline void add_edge(int u,int v){ adj[u]|=((bs)1<<v); adj[v]|=((bs)1<<u); ne++; }
static inline void del_edge(int u,int v){ adj[u]&=~((bs)1<<v); adj[v]&=~((bs)1<<u); ne--; }
void collect_edges(int *a,int *b,int *cnt){ int c=0;
  for(int i=0;i<N;i++){ bs m=adj[i] & ~((((bs)1)<<(i+1))-1);
    for(int w=0;w<2;w++){ unsigned long long mm=(unsigned long long)(m>>(64*w)); while(mm){int j=64*w+__builtin_ctzll(mm); mm&=mm-1; a[c]=i; b[c]=j; c++;} } }
  *cnt=c; }
bs best[N]; int bestne=0;
void save(const char*fn){ FILE*f=fopen(fn,"w"); int a[3000],b[3000],c; collect_edges(a,b,&c); for(int i=0;i<c;i++) fprintf(f,"%d %d\n",a[i],b[i]); fclose(f);}
double now(){ struct timespec t; clock_gettime(CLOCK_MONOTONIC,&t); return t.tv_sec+1e-9*t.tv_nsec; }
static unsigned long long rs=88172645463325252ULL;
static inline unsigned long long rnd(){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline double rnd01(){ return (rnd()>>11)*(1.0/9007199254740992.0); }
int pl[N*N/2+8][2]; int npl=0;
void shuffle_pairs(){ for(int i=npl-1;i>0;i--){ int r=rnd()%(i+1); int a=pl[i][0],b=pl[i][1]; pl[i][0]=pl[r][0];pl[i][1]=pl[r][1];pl[r][0]=a;pl[r][1]=b; } }
void fill(){ int changed=1;
  while(changed){ changed=0; shuffle_pairs();
    for(int i=0;i<npl;i++){ int u=pl[i][0],v=pl[i][1]; if(!okpair(u,v)) continue; if((adj[u]>>v)&1) continue; if(addable_fast(u,v)){ add_edge(u,v); changed=1; } } } }
void load(const char*fn){ FILE*f=fopen(fn,"r"); int u,v; memset(adj,0,sizeof(adj)); ne=0;
  while(fscanf(f,"%d %d",&u,&v)==2){ add_edge(u,v);} fclose(f); }
int main(int argc,char**argv){
  double tl=atof(argv[1]); const char*fn=argv[2]; MODE=atoi(argv[3]); if(argc>4) rs=strtoull(argv[4],0,10);
  const char*init = argc>5?argv[5]:0;
  npl=0; for(int i=0;i<N;i++) for(int j=i+1;j<N;j++){ if(!okpair(i,j))continue; pl[npl][0]=i; pl[npl][1]=j; npl++; }
  double t0=now(); long iters=0,acc=0;
  if(init){ load(init); bestne=ne; memcpy(best,adj,sizeof(adj)); fprintf(stderr,"init %d\n",ne); }
  while(now()-t0<tl){
    iters++;
    memset(adj,0,sizeof(adj)); ne=0;
    int r=rnd()%100;
    if(bestne>0 && r<80){ memcpy(adj,best,sizeof(best)); ne=bestne;
      int R=1+rnd()%5; if(rnd()%15==0) R=8+rnd()%20;
      for(int k=0;k<R;k++){ int a[3000],b[3000],c; collect_edges(a,b,&c); if(!c)break; int q=rnd()%c; del_edge(a[q],b[q]); }
      /* repair: force-add a random non-edge with deletions then refill */
      if(rnd()%2==0){ for(int tries=0;tries<3;tries++){ int q=rnd()%npl; int u=pl[q][0],v=pl[q][1]; if((adj[u]>>v)&1) continue;
          int pe[6],np; int guard=0;
          while(conflict(u,v,pe,&np) && guard++<20){ int L=np-1; int pick=1+rnd()%(L-1); del_edge(pe[pick],pe[pick+1]); }
          if(guard<20) add_edge(u,v); } }
    } else if(bestne>0){ memcpy(adj,best,sizeof(best)); ne=bestne; }
    fill();
    if(ne>bestne){ bestne=ne; memcpy(best,adj,sizeof(adj)); save(fn); fprintf(stderr,"%d at it %ld t=%.1f\n",bestne,iters,now()-t0); acc=0; }
  }
  save(fn); fprintf(stderr,"iters=%ld best=%d\n",iters,bestne); printf("SCORE %d\n",bestne); return 0; }
