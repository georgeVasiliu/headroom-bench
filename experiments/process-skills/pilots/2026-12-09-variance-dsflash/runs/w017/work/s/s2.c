#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <time.h>

#define N 77
typedef unsigned __int128 u128;
static u128 adj[N];
static int curE;
static uint64_t rs=88172645463325252ULL;
static inline uint64_t xr(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline int rnd(int n){ return (int)(xr()%(uint64_t)n); }
static inline int ctz128(u128 x){ uint64_t lo=(uint64_t)x; if(lo) return __builtin_ctzll(lo); return 64+__builtin_ctzll((uint64_t)(x>>64)); }
static inline int has(int u,int v){ return (int)((adj[u]>>v)&1); }
static inline void addE(int u,int v){ adj[u]|=((u128)1<<v); adj[v]|=((u128)1<<u); curE++; }
static inline void delE(int u,int v){ adj[u]&=~((u128)1<<v); adj[v]&=~((u128)1<<u); curE--; }

static int pu[3000],pv[3000],np;

#define MAXP 200
typedef struct { unsigned char L; unsigned char a[4],b[4]; } Path;
static Path paths[MAXP];

static int find_paths(int u,int v, Path*ps,int maxp){
  int cnt=0; u128 m,Nu=adj[u],Nv=adj[v];
  m=Nu;
  while(m){ int x=ctz128(m); m&=m-1;
    u128 t=adj[x]&Nv&~((u128)1<<x);
    while(t){ int y=ctz128(t); t&=t-1;
      if(cnt<maxp){ Path*p=&ps[cnt++]; p->L=3; p->a[0]=u;p->b[0]=x; p->a[1]=x;p->b[1]=y; p->a[2]=y;p->b[2]=v; }
      else return cnt;
    }
  }
  m=Nu;
  while(m){ int x=ctz128(m); m&=m-1;
    u128 my=adj[x]&~((u128)1<<u)&~((u128)1<<v);
    while(my){ int y=ctz128(my); my&=my-1;
      u128 t=adj[y]&Nv&~((u128)1<<x);
      while(t){ int z=ctz128(t); t&=t-1;
        if(cnt<maxp){ Path*p=&ps[cnt++]; p->L=4; p->a[0]=u;p->b[0]=x; p->a[1]=x;p->b[1]=y; p->a[2]=y;p->b[2]=z; p->a[3]=z;p->b[3]=v; }
        else return cnt;
      }
    }
  }
  return cnt;
}

// greedy fill: add all zero-conflict non-edges, random order, repeat
static int fill(void){
  int added=0,changed=1;
  while(changed){ changed=0;
    for(int i=0;i<np;i++){ int t=rnd(np); int a=pu[t],b=pv[t];
      if(!has(a,b)&&find_paths(a,b,paths,1)==0){ addE(a,b); changed=1; added++; } }
  }
  return added;
}

static u128 bestAdj[N]; static int bestE=-1; static long long bestiter=0;
static void save_best(long long it){
  FILE*f=fopen("/work/s/best.txt","w");
  for(int u=0;u<N;u++) for(int v=u+1;v<N;v++) if((bestAdj[u]>>v)&1) fprintf(f,"%d %d\n",u,v);
  fclose(f);
}

int main(int argc,char**argv){
  double tlim=argc>1?atof(argv[1]):20.0;
  if(argc>2) rs=(uint64_t)atoll(argv[2])*2654435761ULL+12345;
  np=0; for(int u=0;u<N;u++) for(int v=u+1;v<N;v++){ pu[np]=u; pv[np]=v; np++; }
  clock_t t0=clock();
  long long it=0;
  memset(adj,0,sizeof(adj)); curE=0; fill();
  bestE=curE; memcpy(bestAdj,adj,sizeof(adj)); save_best(it);
  fprintf(stderr,"init %d\n",curE);
  int sinceBest=0;
  while(1){
    // choose a move: sample non-edges, find min repair cost >=1
    int bestCost=999, bu=-1,bv=-1;
    for(int s=0;s<12;s++){
      int a=rnd(N),b=rnd(N); if(a==b) continue; if(a>b){int t=a;a=b;b=t;}
      if(has(a,b)) continue;
      int c=find_paths(a,b,paths,MAXP);
      if(c==0) continue;
      if(c<bestCost){ bestCost=c; bu=a; bv=b; }
    }
    if(bu>=0){
      // greedy hitting set
      int c=find_paths(bu,bv,paths,MAXP);
      // mark covered
      int cov[MAXP]; memset(cov,0,sizeof(int)*c);
      int remaining=c;
      int removed[8],nr=0;
      while(remaining>0 && nr<6){
        // count for each edge how many uncovered paths contain it
        int be=-1,buu=0,bvv=0,bc=-1;
        for(int i=0;i<c;i++){ if(cov[i]) continue; Path*p=&paths[i];
          for(int j=0;j<p->L;j++){ int x=p->a[j],y=p->b[j];
            int cnt=0;
            for(int k=0;k<c;k++){ if(cov[k]) continue; Path*q=&paths[k];
              for(int l=0;l<q->L;l++) if((q->a[l]==x&&q->b[l]==y)||(q->a[l]==y&&q->b[l]==x)){cnt++;break;}
            }
            if(cnt>bc){bc=cnt;be=i;buu=x;bvv=y;}
          }
        }
        if(be<0) break;
        delE(buu,bvv); removed[nr++]=be; // store index hack
        for(int k=0;k<c;k++){ if(cov[k]) continue; Path*q=&paths[k];
          for(int l=0;l<q->L;l++) if((q->a[l]==buu&&q->b[l]==bvv)||(q->a[l]==bvv&&q->b[l]==buu)){cov[k]=1;remaining--;break;}
        }
      }
      // now add bu-bv if safe
      if(find_paths(bu,bv,paths,1)==0) addE(bu,bv);
    }
    fill();
    it++;
    if(curE>bestE){ bestE=curE; memcpy(bestAdj,adj,sizeof(adj)); save_best(it); sinceBest=0;
      fprintf(stderr,"best %d it %lld t %.1f\n",bestE,it,((double)(clock()-t0))/CLOCKS_PER_SEC); }
    else { sinceBest++; if(sinceBest>200){ memcpy(adj,bestAdj,sizeof(adj)); curE=bestE; sinceBest=0; } }
    if(((double)(clock()-t0))/CLOCKS_PER_SEC>tlim) break;
  }
  printf("BEST %d\n",bestE);
  return 0;
}
