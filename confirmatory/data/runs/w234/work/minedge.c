#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#define NX 7
#define NY 8
#define NZ 9
#define NV 504
static int adj[NV][6];
static unsigned long long rs=123456789ULL;
static inline unsigned long long rnd(){rs^=rs<<13;rs^=rs>>7;rs^=rs<<17;return rs;}
static inline int rndi(int n){return (int)(rnd()%n);}
int main(int argc,char**argv){
  int nb[6][3]={{1,0,0},{-1,0,0},{0,1,0},{0,-1,0},{0,0,1},{0,0,-1}};
  for(int x=0;x<NX;x++)for(int y=0;y<NY;y++)for(int z=0;z<NZ;z++){
    int v=(x*NY+y)*NZ+z;
    for(int k=0;k<6;k++){int a=(x+nb[k][0]+NX)%NX,b=(y+nb[k][1]+NY)%NY,c=(z+nb[k][2]+NZ)%NZ;adj[v][k]=(a*NY+b)*NZ+c;}
  }
  int u=atoi(argv[1]);
  double tmax=argc>2?atof(argv[2]):3.0;
  clock_t t0=clock();
  int in[NV]; memset(in,0,sizeof in);
  /* init random u */
  int cntu=0;
  while(cntu<u){int v=rndi(NV); if(!in[v]){in[v]=1;cntu++;}}
  long e=0;
  for(int v=0;v<NV;v++) if(in[v]) for(int k=0;k<6;k++) if(in[adj[v][k]]) e++;
  e/=2;
  int best=e;
  while((double)(clock()-t0)/CLOCKS_PER_SEC<tmax){
    /* pick random in-vertex and random out-vertex, compute delta */
    int a=rndi(NV); if(!in[a]) continue;
    int b=rndi(NV); if(in[b]) continue;
    int da=0,db=0;
    for(int k=0;k<6;k++){ if(in[adj[a][k]]) da++; if(in[adj[b][k]]) db++; }
    int shared=0;
    for(int k=0;k<6;k++) if(adj[a][k]==b) {shared=1;break;}
    /* delta: remove a: -da; add b: +db; but b's neighbor a removed: if shared, b gains a not present -> db counted a as in; so adjust */
    int d = -da + db - (shared?1:0);
    if(d<=0 || (rnd()%1000)<3){ in[a]=0;in[b]=1;e+=d; if(e<best){best=e;} }
  }
  printf("u=%d mine=%ld required_for_m=%d\n",u,best,(1511-best)/5);
  return 0;
}
