#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#define N 47
#define NC 2209
#define MAXPL 20000
#define MAXCP 700
static unsigned long long rngs=88172645463325252ULL;
static inline unsigned long long rnd(){ rngs^=rngs<<13; rngs^=rngs>>7; rngs^=rngs<<17; return rngs; }
static int shapes[8][7][2]={
 {{0,0},{0,1},{0,2},{0,3},{1,1},{2,0},{2,1}},
 {{0,0},{0,1},{0,2},{0,3},{1,2},{2,2},{2,3}},
 {{0,0},{0,1},{1,1},{2,0},{2,1},{2,2},{2,3}},
 {{0,0},{0,2},{1,0},{1,1},{1,2},{2,0},{3,0}},
 {{0,0},{0,2},{1,0},{1,1},{1,2},{2,2},{3,2}},
 {{0,0},{1,0},{2,0},{2,1},{2,2},{3,0},{3,2}},
 {{0,2},{0,3},{1,2},{2,0},{2,1},{2,2},{2,3}},
 {{0,2},{1,2},{2,0},{2,1},{2,2},{3,0},{3,2}}
};
int pl[MAXPL][7]; int npl=0;
int cellPl[NC][MAXCP]; int cellCnt[NC];
unsigned char occ[NC];
unsigned char alive[MAXPL];
int cnt[NC]; int stamp[MAXPL]; int curstamp=0;
int sol[400],nsol,bestSol[400],nbest=0;
int cellList[NC],ncell;
double t0;
double now(){return (double)(clock()-t0)/CLOCKS_PER_SEC;}
void genPl(){
  npl=0; for(int c=0;c<NC;c++)cellCnt[c]=0;
  for(int s=0;s<8;s++){
    int mx=0,my=0;
    for(int k=0;k<7;k++){if(shapes[s][k][0]>mx)mx=shapes[s][k][0]; if(shapes[s][k][1]>my)my=shapes[s][k][1];}
    for(int dx=0;dx+mx<N;dx++)for(int dy=0;dy+my<N;dy++){
      for(int k=0;k<7;k++) pl[npl][k]=(dy+shapes[s][k][1])*N+(dx+shapes[s][k][0]);
      npl++;
    }
  }
  for(int p=0;p<npl;p++)for(int k=0;k<7;k++){int c=pl[p][k]; if(cellCnt[c]>=MAXCP){fprintf(stderr,"MAXCP overflow\n");exit(1);} cellPl[c][cellCnt[c]++]=p;}
}
void place(int p){
  curstamp++;
  for(int k=0;k<7;k++) occ[pl[p][k]]=1;
  for(int k=0;k<7;k++){int c=pl[p][k];
    for(int j=0;j<cellCnt[c];j++){int q=cellPl[c][j];
      if(alive[q]&&stamp[q]!=curstamp){stamp[q]=curstamp;alive[q]=0;
        for(int t=0;t<7;t++)cnt[pl[q][t]]--;
      }
    }
  }
  sol[nsol++]=p;
}
void resetState(){
  memset(occ,0,NC);
  for(int p=0;p<npl;p++)alive[p]=1;
  for(int c=0;c<NC;c++)cnt[c]=cellCnt[c];
  nsol=0;
}
int greedyRest(){
  resetState();
  int cand[MAXCP];
  while(1){
    int best=-1,bc=1000000;
    for(int i=0;i<ncell;i++){int c=cellList[i]; if(!occ[c]&&cnt[c]>0&&cnt[c]<bc){bc=cnt[c];best=c; if(bc==1)break;}}
    if(best<0)break;
    int m=0;
    for(int j=0;j<cellCnt[best];j++){int q=cellPl[best][j]; if(alive[q])cand[m++]=q;}
    if(m==0)break;
    place(cand[rnd()%m]);
  }
  return nsol;
}
void saveSol(const char*outf){
  FILE*f=fopen(outf,"w");
  for(int i=0;i<nbest;i++){for(int k=0;k<7;k++)fprintf(f,"%d %d ",pl[bestSol[i]][k]%N,pl[bestSol[i]][k]/N);fprintf(f,"\n");}
  fclose(f);
}
// ---------- LNS ----------
int inR[NC]; int Rlist[NC]; int nr;
int bestCnt,ncur,curPlace[400],bestPlace[400];
long long nodes,nodeLimit;
void dfsRepack(int idx,int cur,int freeCnt){
  if(cur+freeCnt/7<=bestCnt)return;
  if(++nodes>nodeLimit)return;
  int i=idx; while(i<nr&&occ[Rlist[i]])i++;
  if(i==nr){ if(cur>bestCnt){bestCnt=cur; memcpy(bestPlace,curPlace,sizeof(int)*ncur);} return; }
  int c=Rlist[i];
  int nc=cellCnt[c];
  int start=rnd()%nc;
  for(int jj=0;jj<nc;jj++){
    int p=cellPl[c][(start+jj)%nc];
    if(!alive2(p))continue;
    int ok=1;
    for(int t=0;t<7;t++){int cc=pl[p][t]; if(!inR[cc]||occ[cc]){ok=0;break;}}
    if(!ok)continue;
    for(int t=0;t<7;t++)occ[pl[p][t]]=1;
    curPlace[ncur++]=p;
    dfsRepack(i+1,cur+1,freeCnt-7);
    ncur--;
    for(int t=0;t<7;t++)occ[pl[p][t]]=0;
    if(nodes>nodeLimit)return;
  }
  dfsRepack(i+1,cur,freeCnt-1);
}
int alive2(int p){return 1;}
int main(int argc,char**argv){
  const char*seedf=argv[1]; double secs=atof(argv[2]); const char*outf=argv[3];
  t0=clock();
  for(int c=0;c<NC;c++)inR[c]=1;
  ncell=NC; for(int c=0;c<NC;c++)cellList[c]=c;
  genPl();
  fprintf(stderr,"placements %d\n",npl);
  // build seed pieces as placement ids
  int seedIdx[400]; int nseed=0;
  if(strcmp(seedf,"-")!=0){
    FILE*f=fopen(seedf,"r"); char line[512];
    while(fgets(line,sizeof line,f)){
      int v[14]; int n=0; char*q=line;
      while(n<14){ while(*q==' '||*q=='\n')q++; if(!*q)break; v[n++]=strtol(q,&q,10);}
      if(n<14)continue;
      int cells[7]; for(int k=0;k<7;k++)cells[k]=v[2*k+1]*N+v[2*k];
      // find placement id matching
      int found=-1;
      for(int p=0;p<npl&&found<0;p++){
        int match=1; int used[7]={0};
        for(int k=0;k<7;k++){int hit=0; for(int t=0;t<7;t++)if(!used[t]&&pl[p][t]==cells[k]){used[t]=1;hit=1;break;} if(!hit){match=0;break;}}
        if(match)found=p;
      }
      if(found>=0)seedIdx[nseed++]=found;
    }
    fclose(f);
  }
  fprintf(stderr,"seed %d\n",nseed);
  // greedy from seed
  int bestOverall=0;
  for(long it=0; now()<secs*0.5; it++){
    resetState();
    for(int i=0;i<nseed;i++) place(seedIdx[i]);
    int cand[MAXCP];
    while(1){
      int best=-1,bc=1000000;
      for(int i=0;i<ncell;i++){int c=cellList[i]; if(!occ[c]&&cnt[c]>0&&cnt[c]<bc){bc=cnt[c];best=c; if(bc==1)break;}}
      if(best<0)break;
      int m=0;
      for(int j=0;j<cellCnt[best];j++){int q=cellPl[best][j]; if(alive[q])cand[m++]=q;}
      if(m==0)break;
      place(cand[rnd()%m]);
    }
    if(nsol>nbest){nbest=nsol;memcpy(bestSol,sol,sizeof(int)*nsol);saveSol(outf);fprintf(stderr,"seed+greedy best %d t=%.1f\n",nbest,now());}
  }
  // LNS
  long long it=0;
  while(now()<secs){
    // current solution in bestSol with occ set
    resetState(); for(int i=0;i<nbest;i++)place(bestSol[i]);
    // find holes
    int holes[NC],nh=0;
    for(int c=0;c<NC;c++) if(!occ[c]) holes[nh++]=c;
    if(nh==0)break;
    int h=holes[rnd()%nh];
    int hx=h%N, hy=h/N;
    int hw=3+(rnd()%4);
    nr=0; int removed[400],nrem=0;
    for(int i=0;i<nbest;i++){
      int p=bestSol[i]; int inter=0;
      for(int t=0;t<7;t++){int x=pl[p][t]%N,y=pl[p][t]/N; if(abs(x-hx)<=hw&&abs(y-hy)<=hw){inter=1;break;}}
      if(inter) removed[nrem++]=p;
    }
    if(nrem>60)continue;
    // build region: removed pieces cells + holes within window
    for(int c=0;c<NC;c++)inR[c]=0;
    for(int i=0;i<nrem;i++){ for(int t=0;t<7;t++){int c=pl[removed[i]][t]; inR[c]=1;} }
    for(int c=0;c<NC;c++) if(!occ[c]){int x=c%N,y=c/N; if(abs(x-hx)<=hw&&abs(y-hy)<=hw) inR[c]=1;}
    // remove pieces
    for(int i=0;i<nrem;i++) for(int t=0;t<7;t++) occ[pl[removed[i]][t]]=0;
    nr=0; for(int c=0;c<NC;c++) if(inR[c]) Rlist[nr++]=c;
    int freeCnt=0; for(int i=0;i<nr;i++) if(!occ[Rlist[i]]) freeCnt++;
    bestCnt=nrem; ncur=0; nodes=0; nodeLimit=300000;
    memcpy(bestPlace,removed,sizeof(int)*nrem); // fallback
    int saveBestCnt=nrem;
    // search
    ncur=0; bestCnt=nrem-1; // look for strictly better
    dfsRepack(0,0,freeCnt);
    if(bestCnt>saveBestCnt){
      // apply: rebuild solution
      int ns2=0; int newSol[400];
      for(int i=0;i<nbest;i++){int p=bestSol[i];int isrem=0;for(int j=0;j<nrem;j++)if(removed[j]==p){isrem=1;break;} if(!isrem)newSol[ns2++]=p;}
      for(int i=0;i<bestCnt;i++)newSol[ns2++]=bestPlace[i];
      nbest=ns2; memcpy(bestSol,newSol,sizeof(int)*ns2); saveSol(outf);
      fprintf(stderr,"LNS improved to %d t=%.1f\n",nbest,now());
    }
    it++;
  }
  fprintf(stderr,"done best=%d iters=%lld\n",nbest,it);
  return 0;
}
