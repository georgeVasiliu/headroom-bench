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
static int *vio,*vpos,nvio;
static int bestsz; static char bestS[V]; static int cursz;
static inline void addvio(int t){vpos[t]=nvio;vio[nvio++]=t;}
static inline void delvio(int t){int p=vpos[t];int l=vio[--nvio];vio[p]=l;vpos[l]=p;}
static inline void addv(int v){
  inS[v]=1;cursz++;int c=0;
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
  inS[v]=0;cursz--;
  for(int i=adjstart[v];i<adjstart[v+1];i++){
    int t=adjlist[i];int *tt=&T[3*t];int a,b;
    if(tt[0]==v){a=tt[1];b=tt[2];}else if(tt[1]==v){a=tt[0];b=tt[2];}else{a=tt[0];b=tt[1];}
    if(inS[a]&&inS[b]){conf--;cv[a]--;cv[b]--;cv[v]--;delvio(t);}
    else if(inS[a])cv[b]--;
    else if(inS[b])cv[a]--;
  }
}
static void save(void){
  FILE*f=fopen("/work/solution.txt","w");
  for(int v=0;v<V;v++)if(bestS[v])fprintf(f,"%d %d\n",v%N,v/N);
  fclose(f);
}
static int fillgreedy(int off){
  int added=0;
  int again=1;
  while(again){
    again=0;
    for(int k=0;k<V;k++){
      int v=(off+k)%V;
      if(!inS[v]&&cv[v]==0){addv(v);added++;again=1;}
    }
  }
  return added;
}
int main(int argc,char**argv){
  int timelimit=argc>1?atoi(argv[1]):60;
  if(argc>2)rs=strtoull(argv[2],0,10)*2654435761ULL+12345;
  int cap=60000;T=malloc(sizeof(int)*3*cap);
  int HS=1<<20;int *h=calloc(HS,sizeof(int));ntri=0;
  for(int p=0;p<V;p++)for(int q=0;q<V;q++){
    if(p==q)continue;
    int px=p%N,py=p/N,qx=q%N,qy=q/N;
    int sx=px+2*qx,sy=py+2*qy;
    if(sx%3||sy%3)continue;
    int r=(sy/3)*N+sx/3;
    int a=p,b=q,c=r;
    if(a>b){int t=a;a=b;b=t;}if(b>c){int t=b;b=c;c=t;}if(a>b){int t=a;a=b;b=t;}
    unsigned key=(unsigned)(a*V*V+b*V+c);
    unsigned idx=(key*2654435761u)%HS;int dup=0;
    while(h[idx]){int o=h[idx]-1;if(T[3*o]==a&&T[3*o+1]==b&&T[3*o+2]==c){dup=1;break;}idx=(idx+1)%HS;}
    if(dup)continue;
    T[3*ntri]=a;T[3*ntri+1]=b;T[3*ntri+2]=c;ntri++;h[idx]=ntri;
  }
  free(h);
  int *deg=calloc(V,sizeof(int));
  for(int i=0;i<ntri;i++){deg[T[3*i]]++;deg[T[3*i+1]]++;deg[T[3*i+2]]++;}
  adjstart=malloc(sizeof(int)*(V+1));adjstart[0]=0;
  for(int i=0;i<V;i++)adjstart[i+1]=adjstart[i]+deg[i];
  adjlist=malloc(sizeof(int)*adjstart[V]);
  int *fl=calloc(V,sizeof(int));
  for(int i=0;i<ntri;i++)for(int k=0;k<3;k++){int v=T[3*i+k];adjlist[adjstart[v]+fl[v]++]=i;}
  free(fl);free(deg);
  vio=malloc(sizeof(int)*ntri);vpos=malloc(sizeof(int)*ntri);
  // initial: randomized greedy
  memset(inS,0,sizeof inS);memset(cv,0,sizeof cv);conf=0;nvio=0;cursz=0;
  fillgreedy(ri(V));
  bestsz=cursz;memcpy(bestS,inS,sizeof inS);save();
  printf("init=%d\n",bestsz);fflush(stdout);
  clock_t t0=clock();
  long long it=0,acc=0;
  char savedS[V];
  while((double)(clock()-t0)/CLOCKS_PER_SEC<timelimit){
    it++;
    memcpy(savedS,inS,sizeof inS);
    int m=cursz;
    int nrem=1+(ri(100)<25?1:0);
    for(int k=0;k<nrem;k++){
      // pick random member
      int cnt=0,chosen=-1;
      int r=ri(cursz);
      for(int v=0;v<V;v++)if(inS[v]){if(cnt==r){chosen=v;break;}cnt++;}
      if(chosen>=0)delv(chosen);
    }
    fillgreedy(ri(V));
    if(cursz>=m){ if(cursz>bestsz){bestsz=cursz;memcpy(bestS,inS,sizeof inS);save();
        printf("size=%d it=%lld t=%.1f\n",bestsz,it,(double)(clock()-t0)/CLOCKS_PER_SEC);fflush(stdout);} }
    else {
      if(ri(1000)<120){/* accept worse */} else {memcpy(inS,savedS,sizeof inS);
        // recompute state
        memset(inS,0,sizeof inS);memset(cv,0,sizeof cv);conf=0;nvio=0;cursz=0;
        for(int v=0;v<V;v++)if(savedS[v])addv(v);
      }
    }
  }
  printf("final=%d iters=%lld\n",bestsz,it);
  return 0;
}
