#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>
#define NV 529
static int NT;
static int (*tri)[3];
static int *incv; static int incstart[NV+1];
static char sel[NV]; static int C, sz;
static int bestsz=0; static char best[NV];
static unsigned long long rs;
static inline unsigned long long rnd(){rs^=rs<<13;rs^=rs>>7;rs^=rs<<17;return rs;}
static inline double rndd(){return (rnd()>>11)*(1.0/9007199254740992.0);}

static int delta(int v){
  int d=0;
  for(int i=incstart[v];i<incstart[v+1];i++){
    int t=incv[i]; int a=tri[t][0],b=tri[t][1],c=tri[t][2];
    int o1,o2;
    if(a==v){o1=b;o2=c;} else if(b==v){o1=a;o2=c;} else {o1=a;o2=b;}
    if(sel[o1]&&sel[o2])d++;
  }
  return d;
}
static void greedy_add_all(){
  int changed=1;
  while(changed){
    changed=0;
    for(int v=0;v<NV;v++) if(!sel[v] && delta(v)==0){sel[v]=1;sz++;changed=1;}
  }
}
static void finish(){
  // remove vertices to fix conflicts: repeatedly pick a conflicting triple, remove vertex with max delta
  int guard=0;
  while(C>0 && guard++<100000){
    // find conflicting triple
    int found=-1;
    for(int t=0;t<NT;t++) if(sel[tri[t][0]]&&sel[tri[t][1]]&&sel[tri[t][2]]){found=t;break;}
    if(found<0)break;
    int bv=-1,bd=-1;
    for(int k=0;k<3;k++){int v=tri[found][k];int d=delta(v);if(d>bd){bd=d;bv=v;}}
    if(bv<0)break;
    C-=bd; sel[bv]=0; sz--; 
  }
  greedy_add_all();
}
static void savebest(){
  if(sz>bestsz){bestsz=sz;memcpy(best,sel,NV);
    FILE*f=fopen("best.txt","w");
    for(int v=0;v<NV;v++)if(best[v])fprintf(f,"%d %d\n",v/23,v%23);
    fclose(f);
    fprintf(stderr,"best %d\n",bestsz);
  }
}
int main(int argc,char**argv){
  double T0=atof(argv[1]), T1=atof(argv[2]); long iters=atol(argv[3]); double lam=atof(argv[4]); rs=atoll(argv[5]);
  FILE*f=fopen("triples.txt","r");
  tri=malloc(sizeof(int)*3*40000);
  while(fscanf(f,"%d %d %d",&tri[NT][0],&tri[NT][1],&tri[NT][2])==3)NT++;
  fclose(f);
  memset(incstart,0,sizeof(incstart));
  for(int t=0;t<NT;t++)for(int k=0;k<3;k++)incstart[tri[t][k]+1]++;
  for(int v=0;v<NV;v++)incstart[v+1]+=incstart[v];
  incv=malloc(sizeof(int)*3*NT);
  int *fill=malloc(sizeof(int)*NV); memcpy(fill,incstart,sizeof(int)*NV);
  for(int t=0;t<NT;t++)for(int k=0;k<3;k++)incv[fill[tri[t][k]]++]=t;
  free(fill);
  // init random
  for(int v=0;v<NV;v++)sel[v]= (rndd()<0.6);
  sz=0;for(int v=0;v<NV;v++)sz+=sel[v];
  C=0;for(int t=0;t<NT;t++)if(sel[tri[t][0]]&&sel[tri[t][1]]&&sel[tri[t][2]])C++;
  if(argc>6){FILE*g=fopen("start.txt","r");int a,b;memset(sel,0,NV);while(fscanf(g,"%d %d",&a,&b)==2)sel[a*23+b]=1;fclose(g);sz=0;for(int v=0;v<NV;v++)sz+=sel[v];C=0;for(int t=0;t<NT;t++)if(sel[tri[t][0]]&&sel[tri[t][1]]&&sel[tri[t][2]])C++;}
  for(long it=0;it<iters;it++){
    double T=T0*pow(T1/T0,(double)it/(double)iters);
    int v=(int)(rnd()%(unsigned)NV);
    int d=delta(v);
    double dE; int newsz,dnewc;
    if(sel[v]){dE=-lam*d+1;newsz=sz-1;dnewc=C-d;}
    else {dE=lam*d-1;newsz=sz+1;dnewc=C+d;}
    if(dE<=0 || rndd()<exp(-dE/T)){
      sel[v]=!sel[v]; sz=newsz; C=dnewc;
      if(C==0){savebest();}
    }
    if(it%200000==0){ if(C==0)savebest(); }
  }
  return 0;
}
