#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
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
static void savebest(){
  if(sz>bestsz){bestsz=sz;memcpy(best,sel,NV);
    FILE*f=fopen("best.txt","w");
    for(int v=0;v<NV;v++)if(best[v])fprintf(f,"%d %d\n",v/23,v%23);
    fclose(f);
    printf("best %d\n",bestsz); fflush(stdout);
  }
}
static void greedy_fill(){
  int changed=1;
  while(changed){changed=0;
    int cnt=0;
    for(int v=0;v<NV;v++)if(!sel[v]&&delta(v)==0){
      // randomized order: collect then pick
      cnt++;
    }
    if(cnt){ // pick random among them
      int pick=(int)(rnd()%(unsigned)cnt),i=0;
      for(int v=0;v<NV;v++)if(!sel[v]&&delta(v)==0){if(i==pick){sel[v]=1;sz++;changed=1;break;}i++;}
    }
  }
}
int main(int argc,char**argv){
  rs=atoll(argv[1]); long iters=atol(argv[2]);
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
  FILE*g=fopen("start.txt","r");
  int a,b;
  if(g){ while(fscanf(g,"%d %d",&a,&b)==2)sel[a*23+b]=1; fclose(g);} 
  sz=0;for(int v=0;v<NV;v++)sz+=sel[v];
  C=0;for(int t=0;t<NT;t++)if(sel[tri[t][0]]&&sel[tri[t][1]]&&sel[tri[t][2]])C++;
  bestsz=sz; memcpy(best,sel,NV);
  char oldsel[NV]; int oldsz,oldC;
  for(long it=0;it<iters;it++){
    memcpy(oldsel,sel,NV); oldsz=sz; oldC=C;
    // pick random vertex not in S
    int cand[NV],nc=0;
    for(int v=0;v<NV;v++)if(!sel[v])cand[nc++]=v;
    if(!nc)break;
    int v=cand[rnd()%(unsigned)nc];
    int d0=delta(v);
    sel[v]=1;sz++;C+=d0;
    // repair: only triples containing v can be violated
    int guard=0;
    while(guard++<50){
      // find violated triple containing v
      int viol[200],nv=0;
      for(int i=incstart[v];i<incstart[v+1];i++){
        int t=incv[i];int a1=tri[t][0],b1=tri[t][1],c1=tri[t][2];
        int o1,o2;
        if(a1==v){o1=b1;o2=c1;} else if(b1==v){o1=a1;o2=c1;} else {o1=a1;o2=b1;}
        if(sel[o1]&&sel[o2])viol[nv++]=t;
      }
      if(!nv)break;
      int t=viol[rnd()%(unsigned)nv];
      int a1=tri[t][0],b1=tri[t][1],c1=tri[t][2];
      int o1,o2;
      if(a1==v){o1=b1;o2=c1;} else if(b1==v){o1=a1;o2=c1;} else {o1=a1;o2=b1;}
      int rv;
      if(rndd()<0.5) rv = (rndd()<0.5? o1:o2);
      else { int d1=delta(o1),d2=delta(o2); rv = (d1>=d2?o1:o2); }
      C-=delta(rv); sz--; sel[rv]=0;
    }
    if(C!=0){ memcpy(sel,oldsel,NV); sz=oldsz; C=oldC; continue; }
    greedy_fill();
    if(sz>oldsz){ savebest(); }
    else {
      // plateau: keep with prob 0.3 if same size, else revert
      if(sz==oldsz && rndd()<0.3){ if(sz>bestsz)savebest(); }
      else { memcpy(sel,oldsel,NV); sz=oldsz; C=oldC; }
    }
    if((it&1023)==0){ if(C==0&&sz>bestsz)savebest(); }
  }
  savebest();
  return 0;
}
