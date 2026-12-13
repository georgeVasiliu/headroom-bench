#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#define N 47
#define NN (N*N)
#define MAXP 320
#define MAXPL 24000

static int pcell[MAXPL][7];
static int np=0;
static int bstart[NN+1];
static int blist[300000];
static unsigned char occ[NN];
static int stackp[MAXP];
static int beststack[MAXP];
static int bestcnt=-1;
static int curcnt=0, curholes=0, rem=NN;
static int maxholes=0;
static long nodes=0;
static clock_t t0;
static double tlimit=9.0;
static int stop=0;

void save(void){
  FILE*f=fopen("solution.txt","w");
  for(int i=0;i<bestcnt;i++){
    int id=beststack[i];
    for(int j=0;j<7;j++){int c=pcell[id][j]; fprintf(f,"%d %d ",c%N,c/N);}
    fprintf(f,"\n");
  }
  fclose(f);
}

void dfs(int first){
  if(stop) return;
  nodes++;
  if((nodes&255)==0){
    double el=(double)(clock()-t0)/CLOCKS_PER_SEC;
    if(el>tlimit){stop=1;return;}
  }
  if(curcnt>bestcnt){bestcnt=curcnt;memcpy(beststack,stackp,sizeof(int)*curcnt);save();}
  if(curcnt + rem/7 <= bestcnt) return;
  int c=first;
  while(c<NN && occ[c]) c++;
  if(c==NN) return;
  for(int k=bstart[c];k<bstart[c+1];k++){
    int id=blist[k];
    int j; for(j=0;j<7;j++) if(occ[pcell[id][j]]) break;
    if(j<7) continue;
    for(j=0;j<7;j++) occ[pcell[id][j]]=1;
    stackp[curcnt++]=id; rem-=7;
    dfs(c+1);
    rem+=7; curcnt--;
    for(j=0;j<7;j++) occ[pcell[id][j]]=0;
    if(stop) return;
  }
  if(curholes<maxholes){
    occ[c]=2; rem--; curholes++;
    dfs(c+1);
    curholes--; rem++; occ[c]=0;
  }
}

static unsigned long rngstate=12345;
static unsigned long rnd(void){ rngstate = rngstate*6364136223846793005UL + 1442695040888963407UL; return (rngstate>>33); }

int main(int argc,char**argv){
  t0=clock();
  if(argc>1) tlimit=atof(argv[1]);
  /* build orientations */
  int base[7][2]={{0,0},{0,1},{0,2},{0,3},{1,1},{2,0},{2,1}};
  int ori[8][7][2]; int no=0;
  int cur[7][2]; memcpy(cur,base,sizeof(base));
  for(int r=0;r<4;r++){
    for(int t=0;t<7;t++){int nx=cur[t][1], ny=-cur[t][0]; cur[t][0]=nx; cur[t][1]=ny;}
    for(int rf=0;rf<2;rf++){
      int q[7][2];
      for(int t=0;t<7;t++){ q[t][0]= rf? -cur[t][0] : cur[t][0]; q[t][1]=cur[t][1]; }
      int mx=q[0][0],my=q[0][1];
      for(int t=1;t<7;t++){ if(q[t][0]<mx)mx=q[t][0]; if(q[t][1]<my)my=q[t][1]; }
      for(int t=0;t<7;t++){q[t][0]-=mx;q[t][1]-=my;}
      int dup=0;
      for(int o=0;o<no;o++){
        int same=1;
        for(int t=0;t<7&&same;t++){int found=0;for(int u=0;u<7;u++) if(ori[o][u][0]==q[t][0]&&ori[o][u][1]==q[t][1]){found=1;break;} if(!found)same=0;}
        if(same){dup=1;break;}
      }
      if(!dup){ memcpy(ori[no],q,sizeof(q)); no++; }
    }
  }
  fprintf(stderr,"orientations=%d\n",no);
  for(int o=0;o<no;o++){
    int w=0,h=0;
    for(int t=0;t<7;t++){ if(ori[o][t][0]>w)w=ori[o][t][0]; if(ori[o][t][1]>h)h=ori[o][t][1]; }
    for(int dx=0;dx+w<N;dx++) for(int dy=0;dy+h<N;dy++){
      if(np>=MAXPL){fprintf(stderr,"overflow\n");exit(1);}
      for(int t=0;t<7;t++) pcell[np][t]=(dy+ori[o][t][1])*N + (dx+ori[o][t][0]);
      np++;
    }
  }
  fprintf(stderr,"placements=%d\n",np);
  memset(bstart,0,sizeof(bstart));
  for(int p=0;p<np;p++) for(int t=0;t<7;t++) bstart[pcell[p][t]+1]++;
  for(int i=0;i<NN;i++) bstart[i+1]+=bstart[i];
  int *fill=(int*)malloc(sizeof(int)*NN); memcpy(fill,bstart,sizeof(int)*NN);
  for(int p=0;p<np;p++) for(int t=0;t<7;t++) blist[fill[pcell[p][t]]++]=p;
  free(fill);
  /* randomized greedy seed */
  int bestseed=-1;
  for(int trial=0;trial<40;trial++){
    memset(occ,0,sizeof(occ));
    int cnt=0,holes=0; int st[MAXP];
    for(int c=0;c<NN;c++){
      if(occ[c]) continue;
      int cand[64]; int nc=0;
      for(int k=bstart[c];k<bstart[c+1];k++){
        int id=blist[k]; int j; for(j=0;j<7;j++) if(occ[pcell[id][j]]) break;
        if(j==7){ if(nc<64) cand[nc++]=id; }
      }
      if(nc==0){ occ[c]=2; holes++; continue; }
      int id=cand[rnd()%nc];
      for(int j=0;j<7;j++) occ[pcell[id][j]]=1;
      st[cnt++]=id;
    }
    if(cnt>bestcnt){ bestcnt=cnt; memcpy(beststack,st,sizeof(int)*cnt); save(); fprintf(stderr,"greedy trial %d -> %d (holes %d)\n",trial,cnt,holes); }
  }
  fprintf(stderr,"seed best=%d\n",bestcnt);
  int hs[5]={4,11,18,25,32};
  for(int i=0;i<5;i++){
    if(stop) break;
    maxholes=hs[i];
    memset(occ,0,sizeof(occ)); rem=NN; curcnt=0; curholes=0;
    fprintf(stderr,"start H=%d at t=%.2f best=%d nodes=%ld\n",maxholes,(double)(clock()-t0)/CLOCKS_PER_SEC,bestcnt,nodes);
    dfs(0);
    fprintf(stderr,"end H=%d t=%.2f best=%d nodes=%ld stop=%d\n",maxholes,(double)(clock()-t0)/CLOCKS_PER_SEC,bestcnt,nodes,stop);
  }
  fprintf(stderr,"FINAL %d\n",bestcnt);
  return 0;
}
