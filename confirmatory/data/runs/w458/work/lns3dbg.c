#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
typedef unsigned long long u64;
#define N 47
#define NC (N*N)
#define MAXPL 20000
#define MAXSLOT 400
#define MAXR 1024
#define MAXDEG 64
#define MAXRP 20000
#define MW 16
static int npl=0;
static int plc[MAXPL][7];
static int nsh; static int shape[8][7][2];
static int cstart[NC+1], clist[NC*60], clen[NC];
static int cum[9], shw[8], shh[8];
static unsigned long long rs=88172645463325252ULL;
static inline u64 rnd(){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs;}
static inline int rndi(int n){ return (int)(rnd()%(unsigned)n); }
static int cellpiece[NC];
static int slotpl[MAXSLOT], slotdead[MAXSLOT];
static int nslots=0, nfree=0, freelist[MAXSLOT*40];
static int curCount=0;
static int rcell[MAXR], ridx[NC], rn;
static int rppl[MAXRP], rpm[MAXRP][MW];
static int cellR[MAXR][MAXDEG], cellRn[MAXR];
static int seen[MAXPL], stamp=0;
static u64 av[MW]; static int availCount;
static int regCount, regBest, regStack[MAXSLOT], regBestStack[MAXSLOT];
static long long nodes, nodeLimit;
static int bestCount=0, bestSol[MAXSLOT];
static char bestFile[256];
static double t0, tLimit; static int timeUp=0;
static double now(){ struct timespec t; clock_gettime(CLOCK_MONOTONIC,&t); return t.tv_sec+1e-9*t.tv_nsec; }
static void saveBest(){
  FILE*f=fopen(bestFile,"w");
  for(int i=0;i<bestCount;i++){int p=bestSol[i];for(int k=0;k<7;k++) fprintf(f,"%d %d ",plc[p][k]%N,plc[p][k]/N); fprintf(f,"\n");}
  fclose(f);
}
static void dfs(){
  if(++nodes>nodeLimit) return;
  if((nodes&1023)==0 && now()-t0>tLimit){timeUp=1;return;}
  int i=-1;
  for(int w=0;w<MW;w++) if(av[w]){ i=(w<<6)+__builtin_ctzll(av[w]); break; }
  if(i<0){ if(regCount>regBest){regBest=regCount; memcpy(regBestStack,regStack,regCount*sizeof(int));} return; }
  if(regCount + availCount/7 <= regBest) return;
  int deg=cellRn[i], s=0;
  if(deg>1) s=rndi(deg);
  for(int k=0;k<deg;k++){
    int rid=cellR[i][(s+k)%deg];
    u64 *m=rpm[rid];
    if((m[0]&~av[0])||(m[1]&~av[1])||(m[2]&~av[2])||(m[3]&~av[3])) continue;
    for(int w=0;w<MW;w++) av[w]&=~m[w];
    availCount-=7; regStack[regCount++]=rid;
    dfs();
    regCount--; availCount+=7;
    for(int w=0;w<MW;w++) av[w]|=m[w];
    if(nodes>nodeLimit||timeUp) return;
  }
  av[i>>6]&=~(1ULL<<(i&63)); availCount--;
  dfs();
  availCount++; av[i>>6]|=1ULL<<(i&63);
}
static int cmpint(const void*a,const void*b){return *(const int*)a-*(const int*)b;}
static int newslot(){ if(nfree>0) return freelist[--nfree]; if(nslots>=MAXSLOT-2){fprintf(stderr,"SLOTOVERFLOW\n");exit(1);} return nslots++; }
int main(int argc,char**argv){
  t0=now();
  tLimit= argc>1?atof(argv[1]):60.0;
  nodeLimit= argc>2?atoll(argv[2]):4000;
  if(argc>3) rs = strtoul(argv[3],0,10)*2654435761ULL+12345;
  strcpy(bestFile, argc>4?argv[4]:"best2.txt");
  int WL= argc>5?atoi(argv[5]):5, WH= argc>6?atoi(argv[6]):8;
  int P[7][2]={{0,0},{0,1},{0,2},{0,3},{1,1},{2,0},{2,1}};
  int cur[7][2]; memcpy(cur,P,sizeof(P));
  for(int r=0;r<4;r++){
    for(int f=0;f<2;f++){
      int t[7][2];
      for(int i=0;i<7;i++){t[i][0]=f?-cur[i][0]:cur[i][0];t[i][1]=cur[i][1];}
      int mx=99,my=99;for(int i=0;i<7;i++){if(t[i][0]<mx)mx=t[i][0];if(t[i][1]<my)my=t[i][1];}
      for(int i=0;i<7;i++){t[i][0]-=mx;t[i][1]-=my;}
      for(int i=0;i<7;i++)for(int j=i+1;j<7;j++) if(t[i][0]>t[j][0]||(t[i][0]==t[j][0]&&t[i][1]>t[j][1])){int a=t[i][0],b=t[i][1];t[i][0]=t[j][0];t[i][1]=t[j][1];t[j][0]=a;t[j][1]=b;}
      int dup=0;
      for(int s2=0;s2<nsh;s2++){int same=1;for(int i=0;i<7;i++) if(shape[s2][i][0]!=t[i][0]||shape[s2][i][1]!=t[i][1]){same=0;break;} if(same){dup=1;break;}}
      if(!dup){memcpy(shape[nsh],t,sizeof(t));nsh++;}
    }
    int t2[7][2];for(int i=0;i<7;i++){t2[i][0]=cur[i][1];t2[i][1]=-cur[i][0];}
    memcpy(cur,t2,sizeof(t2));
  }
  int c=0;
  for(int s=0;s<nsh;s++){
    int w=0,h=0;for(int i=0;i<7;i++){if(shape[s][i][0]+1>w)w=shape[s][i][0]+1;if(shape[s][i][1]+1>h)h=shape[s][i][1]+1;}
    shw[s]=w;shh[s]=h;cum[s]=c;
    for(int x=0;x+w<=N;x++)for(int y=0;y+h<=N;y++){
      for(int i=0;i<7;i++) plc[c][i]=(x+shape[s][i][0])*N+(y+shape[s][i][1]);
      c++;
    }
  }
  cum[nsh]=c; npl=c;
  for(int i=0;i<NC;i++) clen[i]=0;
  for(int p=0;p<npl;p++) for(int i=0;i<7;i++) clen[plc[p][i]]++;
  cstart[0]=0; for(int i=0;i<NC;i++) cstart[i+1]=cstart[i]+clen[i];
  int *fill=malloc(sizeof(int)*NC); for(int i=0;i<NC;i++) fill[i]=cstart[i];
  for(int i=0;i<NC;i++) clen[i]=0;
  for(int p=0;p<npl;p++) for(int i=0;i<7;i++){int cc=plc[p][i]; clist[fill[cc]++]=p; clen[cc]++;}
  free(fill);
  for(int i=0;i<NC;i++) cellpiece[i]=-1;
  // optional init from file
  int loaded=0;
  if(argc>7){
    FILE*f=fopen(argv[7],"r");
    if(f){
      int v[14];
      while(1){
        int got=0; for(int k=0;k<14;k++){ if(fscanf(f,"%d",&v[k])!=1){got=1;break;} }
        if(got) break;
        int minx=99,miny=99;
        for(int k=0;k<7;k++){int x=v[2*k],y=v[2*k+1]; if(x<minx)minx=x; if(y<miny)miny=y;}
        int t[7][2];
        for(int k=0;k<7;k++){t[k][0]=v[2*k]-minx;t[k][1]=v[2*k+1]-miny;}
        for(int i=0;i<7;i++)for(int j=i+1;j<7;j++) if(t[i][0]>t[j][0]||(t[i][0]==t[j][0]&&t[i][1]>t[j][1])){int a=t[i][0],b=t[i][1];t[i][0]=t[j][0];t[i][1]=t[j][1];t[j][0]=a;t[j][1]=b;}
        int s=-1;
        for(int s2=0;s2<nsh;s2++){int same=1;for(int i=0;i<7;i++) if(shape[s2][i][0]!=t[i][0]||shape[s2][i][1]!=t[i][1]){same=0;break;} if(same){s=s2;break;}}
        if(s<0){ fprintf(stderr,"bad piece\n"); break;}
        int pid=cum[s]+minx*(N-shh[s]+1)+miny;
        int ok=1; for(int i=0;i<7;i++) if(cellpiece[plc[pid][i]]>=0){ok=0;break;}
        if(!ok){ fprintf(stderr,"conflict on load\n"); break;}
        int sl=newslot(); slotpl[sl]=pid; slotdead[sl]=0;
        for(int i=0;i<7;i++) cellpiece[plc[pid][i]]=sl;
        curCount++; loaded++;
      }
      fclose(f);
    }
    fprintf(stderr,"loaded %d\n",loaded);
  }
  if(!loaded){
    int order[NC]; for(int i=0;i<NC;i++) order[i]=i;
    for(int i=NC-1;i>0;i--){int j=rndi(i+1);int t=order[i];order[i]=order[j];order[j]=t;}
    for(int oi=0;oi<NC;oi++){
      int cc=order[oi]; if(cellpiece[cc]>=0) continue;
      int s=cstart[cc], len=clen[cc], off=rndi(len);
      for(int k=0;k<len;k++){
        int p=clist[s+(off+k)%len]; int ok=1;
        for(int i=0;i<7;i++) if(cellpiece[plc[p][i]]>=0){ok=0;break;}
        if(!ok) continue;
        int sl=newslot(); slotpl[sl]=p; slotdead[sl]=0;
        for(int i=0;i<7;i++) cellpiece[plc[p][i]]=sl;
        curCount++; break;
      }
    }
  }
  bestCount=curCount; { int k=0; for(int i=0;i<nslots;i++) if(!slotdead[i]) bestSol[k++]=slotpl[i]; }
  saveBest(); fprintf(stderr,"start %d\n",curCount);
  long long iters=0;
  while(now()-t0<tLimit){
    if(iters<20000){
      static int chk[NC]; for(int i=0;i<NC;i++) chk[i]=-1; int alive=0;
      for(int i=0;i<nslots;i++) if(!slotdead[i]){alive++; for(int k=0;k<7;k++){int cc=plc[slotpl[i]][k]; if(chk[cc]>=0){fprintf(stderr,"PRE OVERLAP it %lld cell %d slots %d %d\n",iters,cc,chk[cc],i); return 5;} chk[cc]=i;}}
      if(alive!=curCount){fprintf(stderr,"PRE COUNT MISMATCH it %lld alive %d cur %d\n",iters,alive,curCount); return 6;}
      for(int i=0;i<NC;i++) if(chk[i]!=cellpiece[i]){fprintf(stderr,"PRE CELLPIECE MISMATCH it %lld cell %d %d vs %d nfree %d nslots %d\n",iters,i,chk[i],cellpiece[i],nfree,nslots); return 7;}
    }
    int w=WL+rndi(WH-WL+1), h=WL+rndi(WH-WL+1);
    int x0=rndi(N-w+1), y0=rndi(N-h+1);
    if((rnd()&1)){
      int c2=-1;
      for(int tr=0;tr<200;tr++){ int q=rndi(NC); if(cellpiece[q]<0){c2=q;break;} }
      if(c2<0) c2=rndi(NC);
      int cx=c2%N, cy=c2/N;
      x0=cx-w/2; y0=cy-h/2; if(x0<0)x0=0; if(y0<0)y0=0; if(x0+w>N)x0=N-w; if(y0+h>N)y0=N-h;
    }
    int removed=0; static int remslots[MAXSLOT];
    for(int x=x0;x<x0+w;x++)for(int y=y0;y<y0+h;y++){
      int cc=x*N+y; int s=cellpiece[cc];
      if(s>=0&&!slotdead[s]){slotdead[s]=1; remslots[removed++]=s; for(int i=0;i<7;i++) cellpiece[plc[slotpl[s]][i]]=-1;}
    }
    if(removed==0) continue;
    rn=0; stamp++;
    for(int i=0;i<NC;i++) ridx[i]=-1;
    for(int x=x0;x<x0+w;x++)for(int y=y0;y<y0+h;y++){int cc=x*N+y; if(cellpiece[cc]<0&&ridx[cc]<0){ridx[cc]=rn; rcell[rn++]=cc;}}
    for(int i=0;i<removed;i++){int*p=plc[slotpl[remslots[i]]]; for(int k=0;k<7;k++) if(ridx[p[k]]<0){ridx[p[k]]=rn; rcell[rn++]=p[k];}}
    if(rn>MAXR){ for(int i=0;i<removed;i++){int s=remslots[i];slotdead[s]=0;int*p=plc[slotpl[s]];for(int k=0;k<7;k++)cellpiece[p[k]]=s;} for(int i=0;i<rn;i++) ridx[rcell[i]]=-1; continue;}
    qsort(rcell,rn,sizeof(int),cmpint);
    for(int i=0;i<rn;i++) ridx[rcell[i]]=i;
    // build region placements
    int nrp=0;
    for(int i=0;i<rn;i++) cellRn[i]=0;
    for(int i=0;i<rn;i++){
      int cc=rcell[i];
      for(int k=cstart[cc];k<cstart[cc+1];k++){
        int pl=clist[k];
        if(seen[pl]==stamp) continue;
        int ok=1; u64 m[MW]; memset(m,0,sizeof(m));
        for(int t=0;t<7;t++){int q=plc[pl][t]; int ri=ridx[q]; if(ri<0){ok=0;break;} m[ri>>6]|=1ULL<<(ri&63);}
        if(!ok) continue;
        seen[pl]=stamp;
        if(nrp>=MAXRP) break;
        rppl[nrp]=pl; memcpy(rpm[nrp],m,sizeof(m)); nrp++;
      }
    }
    for(int rid=0;rid<nrp;rid++){
      for(int t=0;t<7;t++){int ri=ridx[plc[rppl[rid]][t]]; if(cellRn[ri]<MAXDEG) cellR[ri][cellRn[ri]++]=rid;}
    }
    for(int i=0;i<MW;i++) av[i]=0;
    for(int i=0;i<rn;i++) av[i>>6]|=1ULL<<(i&63);
    availCount=rn; regCount=0; regBest=0; nodes=0;
    dfs();
    int accept = regBest>=removed;
    if(accept){
      for(int i=0;i<removed;i++) freelist[nfree++]=remslots[i];
      for(int i=0;i<regBest;i++){int rid=regBestStack[i];int p=rppl[rid];int sl=newslot();slotpl[sl]=p;slotdead[sl]=0;for(int k=0;k<7;k++) cellpiece[plc[p][k]]=sl;}
      curCount+=regBest-removed;
      if(curCount>bestCount){bestCount=curCount;int k=0;for(int i=0;i<nslots;i++) if(!slotdead[i]) bestSol[k++]=slotpl[i];saveBest();fprintf(stderr,"best %d %.1fs it %lld\n",bestCount,now()-t0,iters);}
    } else {
      for(int i=0;i<removed;i++){int s=remslots[i];slotdead[s]=0;int*p=plc[slotpl[s]];for(int k=0;k<7;k++)cellpiece[p[k]]=s;}
    }
    for(int i=0;i<rn;i++) ridx[rcell[i]]=-1;
    iters++;
    if(timeUp) break;
  }
  fprintf(stderr,"final %d iters %lld\n",bestCount,iters);
  return 0;
}
