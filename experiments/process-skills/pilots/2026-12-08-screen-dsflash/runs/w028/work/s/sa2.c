#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#define NV 529
static int NT; static int (*tri)[3];
static int *incv; static int incstart[NV+1];
static char sel[NV]; static int C, sz;
static int bestsz=0; static char best[NV];
static unsigned long long rs;
static inline unsigned long long rnd(){rs^=rs<<13;rs^=rs>>7;rs^=rs<<17;return rs;}
static inline double rndd(){return (rnd()>>11)*(1.0/9007199254740992.0);}
static int delta(int v){
  int d=0;
  for(int i=incstart[v];i<incstart[v+1];i++){
    int t=incv[i]; int a=tri[t][0],b=tri[t][1],c=tri[t][2]; int o1,o2;
    if(a==v){o1=b;o2=c;} else if(b==v){o1=a;o2=c;} else {o1=a;o2=b;}
    if(sel[o1]&&sel[o2])d++;
  } return d;
}
static void greedy_fill(){
  int changed=1;
  while(changed){ changed=0;
    for(int v=0;v<NV;v++) if(!sel[v]&&delta(v)==0){sel[v]=1;sz++;changed=1;}
  }
}
static void savebest(){
  if(sz>bestsz){bestsz=sz;memcpy(best,sel,NV);
    FILE*f=fopen("best2.txt","w");
    for(int v=0;v<NV;v++)if(best[v])fprintf(f,"%d %d\n",v/23,v%23);
    fclose(f); printf("best %d\n",bestsz); fflush(stdout);}
}
int main(int argc,char**argv){
  double T0=atof(argv[1]),T1=atof(argv[2]); long iters=atol(argv[3]); double lam=atof(argv[4]); rs=atoll(argv[5]);
  FILE*f=fopen("triples.txt","r"); tri=malloc(sizeof(int)*3*40000);
  while(fscanf(f,"%d %d %d",&tri[NT][0],&tri[NT][1],&tri[NT][2])==3)NT++; fclose(f);
  memset(incstart,0,sizeof(incstart));
  for(int t=0;t<NT;t++)for(int k=0;k<3;k++)incstart[tri[t][k]+1]++;
  for(int v=0;v<NV;v++)incstart[v+1]+=incstart[v];
  incv=malloc(sizeof(int)*3*NT); int*fill=malloc(sizeof(int)*NV); memcpy(fill,incstart,sizeof(int)*NV);
  for(int t=0;t<NT;t++)for(int k=0;k<3;k++)incv[fill[tri[t][k]]++]=t; free(fill);
  FILE*g=fopen("start2.txt","r"); int a,b;
  if(g){while(fscanf(g,"%d %d",&a,&b)==2)sel[a*23+b]=1; fclose(g);} else { for(int v=0;v<NV;v++) sel[v]=(rndd()<0.55); }
  sz=0;for(int v=0;v<NV;v++)sz+=sel[v];
  C=0;for(int t=0;t<NT;t++)if(sel[tri[t][0]]&&sel[tri[t][1]]&&sel[tri[t][2]])C++;
  bestsz=0;
  for(long it=0;it<iters;it++){
    double T=T0*pow(T1/T0,(double)it/(double)iters);
    int v=(int)(rnd()%(unsigned)NV); int d=delta(v); double dE; int nsz,nc;
    if(sel[v]){dE=-lam*d+1;nsz=sz-1;nc=C-d;} else {dE=lam*d-1;nsz=sz+1;nc=C+d;}
    if(dE<=0||rndd()<exp(-dE/T)){ sel[v]=!sel[v]; sz=nsz; C=nc;
      if(C==0){ greedy_fill(); savebest(); }
    }
  }
  if(C==0){greedy_fill();savebest();}
  printf("final %d\n",bestsz);
  return 0;
}
