#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#define N 47
#define NC (N*N)
#define MAXPL 20000
#define MAXP 400
#define MAXREG 1200

static int npl=0;
static int plc[MAXPL][7];
static int nsh;
static int shape[8][7][2];
static int cstart[NC+1];
static int clist[NC*60];
static int clen[NC];

static unsigned long rs=123456789;
static inline unsigned rnd(){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return (unsigned)rs;}
static inline int rndi(int n){ return (int)(rnd()%(unsigned)n); }

static int cellpiece[NC];
static int slotpl[MAXP];
static int slotdead[MAXP];
static int nslots=0;
static int curCount=0;
static int freelist[MAXP*100]; static int nfree=0;

static int avail[NC];
static int rlist[MAXREG]; static int rn;
static int availCount;
static int regCount, regBest;
static int regStack[MAXP], regBestStack[MAXP];
static long long nodes, nodeLimit;
static int timeUp;

static int bestCount=0;
static int bestSol[MAXP];
static char bestFile[256];

static double now(){ struct timespec t; clock_gettime(CLOCK_MONOTONIC,&t); return t.tv_sec + 1e-9*t.tv_nsec; }
static double t0;
static double tLimit;

static void saveBest(){
  FILE*f=fopen(bestFile,"w");
  for(int i=0;i<bestCount;i++){
    int p=bestSol[i];
    for(int k=0;k<7;k++) fprintf(f,"%d %d ",plc[p][k]%N, plc[p][k]/N);
    fprintf(f,"\n");
  }
  fclose(f);
}

static void dfs(){
  nodes++;
  if(nodes>nodeLimit) return;
  if((nodes&255)==0 && now()-t0>tLimit){ timeUp=1; return; }
  int c=-1;
  for(int i=0;i<rn;i++) if(avail[rlist[i]]){c=rlist[i];break;}
  if(c<0){ if(regCount>regBest){regBest=regCount; memcpy(regBestStack,regStack,regCount*sizeof(int));} return;}
  if(regCount + availCount/7 <= regBest) return;
  int s=cstart[c], len=clen[c];
  int off = (len>1)? rndi(len):0;
  for(int k=0;k<len;k++){
    int p=clist[s+(off+k)%len];
    int ok=1;
    const int*q=plc[p];
    for(int i=0;i<7;i++) if(!avail[q[i]]){ok=0;break;}
    if(!ok) continue;
    for(int i=0;i<7;i++) avail[q[i]]=0;
    availCount-=7;
    regStack[regCount++]=p;
    dfs();
    regCount--;
    availCount+=7;
    for(int i=0;i<7;i++) avail[q[i]]=1;
    if(nodes>nodeLimit||timeUp) return;
  }
  avail[c]=0; availCount--;
  dfs();
  availCount++;
  avail[c]=1;
}

static int cmpint(const void*a,const void*b){ return *(const int*)a-*(const int*)b; }
static int newslot(){ if(nfree>0) return freelist[--nfree]; return nslots++; }

int main(int argc,char**argv){
  t0=now();
  tLimit = argc>1? atof(argv[1]) : 100.0;
  nodeLimit = argc>2? atoll(argv[2]) : 30000;
  if(argc>3) rs = strtoul(argv[3],0,10)*2654435761u+12345;
  strcpy(bestFile, argc>4? argv[4] : "best.txt");
  int WLO = argc>5? atoi(argv[5]) : 8;
  int WHI = argc>6? atoi(argv[6]) : 16;
  if(rnd()==0) rs=1;
  // shapes
  int P[7][2]={{0,0},{0,1},{0,2},{0,3},{1,1},{2,0},{2,1}};
  int cur[7][2]; memcpy(cur,P,sizeof(P));
  for(int r=0;r<4;r++){
    for(int f=0;f<2;f++){
      int t[7][2];
      for(int i=0;i<7;i++){t[i][0]= f?-cur[i][0]:cur[i][0]; t[i][1]=cur[i][1];}
      int mx=99,my=99; for(int i=0;i<7;i++){if(t[i][0]<mx)mx=t[i][0];if(t[i][1]<my)my=t[i][1];}
      for(int i=0;i<7;i++){t[i][0]-=mx;t[i][1]-=my;}
      for(int i=0;i<7;i++)for(int j=i+1;j<7;j++) if(t[i][0]>t[j][0]||(t[i][0]==t[j][0]&&t[i][1]>t[j][1])){int a=t[i][0],b=t[i][1];t[i][0]=t[j][0];t[i][1]=t[j][1];t[j][0]=a;t[j][1]=b;}
      int dup=0;
      for(int s=0;s<nsh;s++){int same=1;for(int i=0;i<7;i++) if(shape[s][i][0]!=t[i][0]||shape[s][i][1]!=t[i][1]){same=0;break;} if(same){dup=1;break;}}
      if(!dup){ memcpy(shape[nsh],t,sizeof(t)); nsh++; }
    }
    int t2[7][2]; for(int i=0;i<7;i++){t2[i][0]=cur[i][1];t2[i][1]=-cur[i][0];}
    memcpy(cur,t2,sizeof(t2));
  }
  // placements
  for(int s=0;s<nsh;s++){
    int w=0,h=0; for(int i=0;i<7;i++){if(shape[s][i][0]+1>w)w=shape[s][i][0]+1; if(shape[s][i][1]+1>h)h=shape[s][i][1]+1;}
    for(int x=0;x+w<=N;x++)for(int y=0;y+h<=N;y++){
      for(int i=0;i<7;i++) plc[npl][i]=(x+shape[s][i][0])*N+(y+shape[s][i][1]);
      npl++;
    }
  }
  // CSR
  for(int c=0;c<NC;c++) clen[c]=0;
  for(int p=0;p<npl;p++) for(int i=0;i<7;i++) clen[plc[p][i]]++;
  cstart[0]=0; for(int c=0;c<NC;c++) cstart[c+1]=cstart[c]+clen[c];
  int *fill=malloc(sizeof(int)*NC); memcpy(fill,cstart,sizeof(int)*NC);
  for(int c=0;c<NC;c++) clen[c]=0;
  for(int p=0;p<npl;p++) for(int i=0;i<7;i++){int c=plc[p][i]; clist[fill[c]++]=p; clen[c]++;}
  free(fill);

  for(int c=0;c<NC;c++) cellpiece[c]=-1;
  // greedy init: random order free cells
  int order[NC]; for(int i=0;i<NC;i++) order[i]=i;
  for(int i=NC-1;i>0;i--){int j=rndi(i+1); int t=order[i];order[i]=order[j];order[j]=t;}
  for(int oi=0;oi<NC;oi++){
    int c=order[oi];
    if(cellpiece[c]>=0) continue;
    int s=cstart[c], len=clen[c];
    int off=rndi(len);
    for(int k=0;k<len;k++){
      int p=clist[s+(off+k)%len];
      int ok=1; for(int i=0;i<7;i++) if(cellpiece[plc[p][i]]>=0){ok=0;break;}
      if(!ok) continue;
      { int s2=newslot(); slotpl[s2]=p; slotdead[s2]=0;
        for(int i=0;i<7;i++) cellpiece[plc[p][i]]=s2;
        curCount++; }
      break;
    }
  }
  bestCount=curCount; for(int i=0;i<nslots;i++) if(!slotdead[i]) {} 
  { int k=0; for(int i=0;i<nslots;i++) if(!slotdead[i]) bestSol[k++]=slotpl[i]; }
  saveBest();
  fprintf(stderr,"init %d\n",curCount);

  int iters=0;
  while(now()-t0 < tLimit){
    // random window
    int w=WLO+rndi(WHI-WLO+1), h=WLO+rndi(WHI-WLO+1);
    int x0=rndi(N-w+1), y0=rndi(N-h+1);
    int removed=0; static int remslots[MAXP];
    for(int x=x0;x<x0+w;x++)for(int y=y0;y<y0+h;y++){
      int c=x*N+y; int s=cellpiece[c];
      if(s>=0 && !slotdead[s]){ slotdead[s]=1; removed++; remslots[removed-1]=s;
        for(int i=0;i<7;i++) cellpiece[plc[slotpl[s]][i]]=-1;
      }
    }
    if(removed==0){
      // window was fully free: nothing to do; skip (rare)
      continue;
    }
    // build avail
    rn=0;
    for(int x=x0;x<x0+w;x++)for(int y=y0;y<y0+h;y++){int c=x*N+y; if(cellpiece[c]<0 && !avail[c]){avail[c]=1; rlist[rn++]=c;}}
    for(int i=0;i<removed;i++){int s=remslots[i]; int*p=plc[slotpl[s]]; for(int k=0;k<7;k++) if(!avail[p[k]]){avail[p[k]]=1; rlist[rn++]=p[k];}}
    qsort(rlist,rn,sizeof(int),cmpint);
    availCount=rn; regCount=0; regBest=0; nodes=0;
    dfs();
    int accept = regBest>removed || (regBest==removed && rndi(100)<20);
    if(accept){
      // apply: slots remslots are dead; add regBestStack
      for(int i=0;i<regBest;i++){
        int p=regBestStack[i];
        int s2=newslot(); slotpl[s2]=p; slotdead[s2]=0;
        for(int k=0;k<7;k++) cellpiece[plc[p][k]]=s2;
      }
      for(int i=0;i<removed;i++) freelist[nfree++]=remslots[i];
      curCount += regBest-removed;
      if(curCount>bestCount){
        bestCount=curCount;
        int k=0; for(int i=0;i<nslots;i++) if(!slotdead[i]) bestSol[k++]=slotpl[i];
        saveBest();
        fprintf(stderr,"best %d at %.1fs it %d\n",bestCount,now()-t0,iters);
      }
    } else {
      // restore removed pieces
      for(int i=0;i<removed;i++){int s=remslots[i]; slotdead[s]=0; int*p=plc[slotpl[s]]; for(int k=0;k<7;k++) cellpiece[p[k]]=s;}
    }
    // clear avail
    for(int i=0;i<rn;i++) avail[rlist[i]]=0;
    iters++;
    if(timeUp) break;
  }
  fprintf(stderr,"final %d iters %d\n",bestCount,iters);
  return 0;
}
