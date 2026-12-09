#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#define N 23
#define V (N*N)
static int ntri;
static int *T;
static int *adjstart, *adjlist;
static unsigned long long rs=88172645463325252ULL;
static inline unsigned long long rnd(){rs^=rs<<13;rs^=rs>>7;rs^=rs<<17;return rs;}
static inline int ri(int m){return (int)(rnd()%(unsigned)m);}
static char inS[V]; static int cv[V]; static int conf;
static int *vio, *vpos, nvio;
static int bestsz; static char bestS[V];
static inline void addvio(int t){vpos[t]=nvio;vio[nvio++]=t;}
static inline void delvio(int t){int p=vpos[t];int l=vio[--nvio];vio[p]=l;vpos[l]=p;}
static inline void addv(int v){
  inS[v]=1;int c=0;
  for(int i=adjstart[v];i<adjstart[v+1];i++){
    int t=adjlist[i];int *tt=&T[3*t];int a,b;
    if(tt[0]==v){a=tt[1];b=tt[2];}else if(tt[1]==v){a=tt[0];b=tt[2];}else{a=tt[0];b=tt[1];}
    if(inS[a]&&inS[b]){conf++;cv[a]++;cv[b]++;c++;addvio(t);}
    else if(inS[a])cv[b]++;
    else if(inS[b])cv[a]++;
  }
  cv[v]=c;
}
static inline void delv(int v){
  inS[v]=0;
  for(int i=adjstart[v];i<adjstart[v+1];i++){
    int t=adjlist[i];int *tt=&T[3*t];int a,b;
    if(tt[0]==v){a=tt[1];b=tt[2];}else if(tt[1]==v){a=tt[0];b=tt[2];}else{a=tt[0];b=tt[1];}
    if(inS[a]&&inS[b]){conf--;cv[a]--;cv[b]--;cv[v]--;delvio(t);}
    else if(inS[a])cv[b]--;
    else if(inS[b])cv[a]--;
  }
}
static void save(const char*path,int sz){
  FILE*f=fopen(path,"w");
  for(int v=0;v<V;v++)if(bestS[v])fprintf(f,"%d %d\n",v%N,v/N);
  fclose(f);
  (void)sz;
}
int main(int argc,char**argv){
  int timelimit = argc>1?atoi(argv[1]):60;
  if(argc>2) rs = strtoull(argv[2],0,10)*2654435761ULL+12345;
  int cap=60000; T=malloc(sizeof(int)*3*cap);
  int HS=1<<20; int *h=calloc(HS,sizeof(int));
  ntri=0;
  for(int p=0;p<V;p++)for(int q=0;q<V;q++){
    if(p==q)continue;
    int px=p%N,py=p/N,qx=q%N,qy=q/N;
    int sx=px+2*qx,sy=py+2*qy;
    if(sx%3||sy%3)continue;
    int r=(sy/3)*N+sx/3;
    int a=p,b=q,c=r;
    if(a>b){int t=a;a=b;b=t;}
    if(b>c){int t=b;b=c;c=t;}
    if(a>b){int t=a;a=b;b=t;}
    unsigned key=(unsigned)(a*V*V+b*V+c);
    unsigned idx=(key*2654435761u)%HS; int dup=0;
    while(h[idx]){int o=h[idx]-1;if(T[3*o]==a&&T[3*o+1]==b&&T[3*o+2]==c){dup=1;break;}idx=(idx+1)%HS;}
    if(dup)continue;
    T[3*ntri]=a;T[3*ntri+1]=b;T[3*ntri+2]=c;ntri++;h[idx]=ntri;
  }
  free(h);
  int *deg=calloc(V,sizeof(int));
  for(int i=0;i<ntri;i++){deg[T[3*i]]++;deg[T[3*i+1]]++;deg[T[3*i+2]]++;}
  adjstart=malloc(sizeof(int)*(V+1)); adjstart[0]=0;
  for(int i=0;i<V;i++)adjstart[i+1]=adjstart[i]+deg[i];
  adjlist=malloc(sizeof(int)*adjstart[V]);
  int *fill=calloc(V,sizeof(int));
  for(int i=0;i<ntri;i++)for(int k=0;k<3;k++){int v=T[3*i+k];adjlist[adjstart[v]+fill[v]++]=i;}
  free(fill);free(deg);
  vio=malloc(sizeof(int)*ntri); vpos=malloc(sizeof(int)*ntri);
  // greedy
  memset(inS,0,sizeof inS);memset(cv,0,sizeof cv);conf=0;nvio=0;
  int size=0;
  while(1){
    int bv=-1,bc=1<<30;
    for(int v=0;v<V;v++)if(!inS[v]&&cv[v]<bc){bc=cv[v];bv=v;}
    if(bv<0||bc>0)break;
    addv(bv);size++;
  }
  printf("greedy=%d\n",size);fflush(stdout);
  memcpy(bestS,inS,sizeof inS); bestsz=size;
  save("/work/solution.txt",bestsz);
  clock_t t0=clock();
  int target=size+1;
  long long steps=0;
  while((double)(clock()-t0)/CLOCKS_PER_SEC < timelimit){
    memset(inS,0,sizeof inS);memset(cv,0,sizeof cv);conf=0;nvio=0;
    int cnt=0;
    for(int v=0;v<V;v++)if(bestS[v]&&cnt<target-1){addv(v);cnt++;}
    while(cnt<target){
      int bv=-1,bc=1<<30;
      for(int k=0;k<64;k++){int v=ri(V);if(inS[v])continue;if(cv[v]<bc){bc=cv[v];bv=v;}}
      if(bv<0){for(int v=0;v<V;v++)if(!inS[v]){bv=v;break;}}
      if(bv<0)break;
      addv(bv);cnt++;
    }
    int maxsteps = 100000;
    for(int s=0;s<maxsteps;s++){
      steps++;
      if(conf==0)break;
      int t=vio[ri(nvio)];
      int *tt=&T[3*t];
      int rv;
      if(ri(100)<8){rv=tt[ri(3)];}
      else{rv=tt[0];if(cv[tt[1]]>cv[rv])rv=tt[1];if(cv[tt[2]]>cv[rv])rv=tt[2];}
      delv(rv);
      int bv=-1,bc=1<<30;
      if(ri(1000)<20){
        for(int k=0;k<2000;k++){int v=ri(V);if(!inS[v]){bv=v;break;}}
      } else {
        for(int k=0;k<64;k++){int v=ri(V);if(inS[v])continue;if(cv[v]<bc){bc=cv[v];bv=v;}}
      }
      if(bv<0)for(int v=0;v<V;v++)if(!inS[v]){bv=v;break;}
      addv(bv);
    }
    if(conf==0){
      bestsz=0;for(int v=0;v<V;v++)if(inS[v])bestsz++;
      memcpy(bestS,inS,sizeof inS);
      save("/work/solution.txt",bestsz);
      printf("size=%d steps=%lld t=%.1f\n",bestsz,steps,(double)(clock()-t0)/CLOCKS_PER_SEC);fflush(stdout);
      target=bestsz+1;
    }
  }
  printf("final best=%d\n",bestsz);
  return 0;
}
