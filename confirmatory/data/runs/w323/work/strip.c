#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#define WMAX 47

static int H, W;
static int FULL;
static signed char *memo;
static long nodes=0;
static clock_t t0;
static double tlim=100.0;
static int timedout=0;

static int nsh;
static int shdx[80][7], shdy[80][7];

static int outn;
static int outc[80][14];
/* per-H stored solutions */
static int soln[9];
static int solc[9][80][14];
static int bestv[9];

static int f(int x,int m0,int m1,int m2,int record);

static int g(int x,int m0,int m1,int m2,int m3,int record){
  if(record) {} 
  nodes++;
  if((nodes&4095)==0){ if((double)(clock()-t0)/CLOCKS_PER_SEC>tlim){timedout=1;return -1000;} }
  int y=-1;
  for(int i=0;i<H;i++) if(!((m0>>i)&1)){y=i;break;}
  if(y<0) return f(x+1,m1,m2,m3,record);
  int best=-1000, bestkind=-2;
  { int v=g(x,m0|(1<<y),m1,m2,m3,0); if(v>best){best=v;bestkind=-1;} }
  for(int s=0;s<nsh;s++){
    int nm0=m0,nm1=m1,nm2=m2,nm3=m3; int ok=1;
    for(int t=0;t<7;t++){
      int dx=shdx[s][t], dy=shdy[s][t];
      int yy=y+dy;
      if(yy<0||yy>=H){ok=0;break;}
      if(x+dx>=W){ok=0;break;}
      int *mm = dx==0?&nm0: dx==1?&nm1: dx==2?&nm2:&nm3;
      if((*mm>>yy)&1){ok=0;break;}
      *mm |= 1<<yy;
    }
    if(!ok) continue;
    int v=g(x,nm0,nm1,nm2,nm3,0);
    if(v+1>best){best=v+1;bestkind=s;}
  }
  if(timedout) return -1000;
  if(record){
    if(bestkind==-1){
      g(x,m0|(1<<y),m1,m2,m3,1);
    } else if(bestkind>=0){
      int s=bestkind; int nm0=m0,nm1=m1,nm2=m2,nm3=m3;
      int cx[7],cy[7];
      for(int t=0;t<7;t++){
        int dx=shdx[s][t],dy=shdy[s][t]; int yy=y+dy;
        cx[t]=x+dx; cy[t]=yy;
        int *mm = dx==0?&nm0: dx==1?&nm1: dx==2?&nm2:&nm3; *mm|=1<<yy;
      }
      for(int t=0;t<7;t++){ outc[outn][2*t]=cx[t]; outc[outn][2*t+1]=cy[t]; }
      outn++;
      g(x,nm0,nm1,nm2,nm3,1);
    }
  }
  return best;
}

static int f(int x,int m0,int m1,int m2,int record){
  if(x>=W) return 0;
  long idx = (((long)x*FULL + m0)*FULL + m1)*FULL + m2;
  if(!record){
    if(memo[idx]!=-128) return memo[idx];
    memo[idx]=-127;
    int v=g(x,m0,m1,m2,0,0);
    if(timedout){ memo[idx]=-128; return -1000; }
    memo[idx]=(signed char)v;
    return v;
  } else {
    return g(x,m0,m1,m2,0,1);
  }
}

static void buildshapes(void){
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
      for(int o=0;o<no&&!dup;o++){
        int same=1;
        for(int t=0;t<7&&same;t++){int found=0;for(int u=0;u<7;u++) if(ori[o][u][0]==q[t][0]&&ori[o][u][1]==q[t][1]){found=1;break;} if(!found)same=0;}
        if(same) dup=1;
      }
      if(!dup){ memcpy(ori[no],q,sizeof(q)); no++; }
    }
  }
  nsh=0;
  for(int o=0;o<no;o++) for(int a=0;a<7;a++){
    if(ori[o][a][0]!=0) continue;
    int ay=ori[o][a][1];
    int tmp[7][2];
    for(int t=0;t<7;t++){ tmp[t][0]=ori[o][t][0]; tmp[t][1]=ori[o][t][1]-ay; }
    /* dedupe */
    int dup=0;
    for(int s=0;s<nsh&&!dup;s++){
      int same=1;
      for(int t=0;t<7&&same;t++){
        int found=0;
        for(int u=0;u<7;u++) if(shdx[s][u]==tmp[t][0]&&shdy[s][u]==tmp[t][1]){found=1;break;}
        if(!found) same=0;
      }
      if(same) dup=1;
    }
    if(!dup){
      for(int t=0;t<7;t++){ shdx[nsh][t]=tmp[t][0]; shdy[nsh][t]=tmp[t][1]; }
      nsh++;
    }
  }
  fprintf(stderr,"shapes=%d\n",nsh);
}

static void writepieces(const char* fn);

static int order[9];
int main(int argc,char**argv){
  t0=clock();
  double total= argc>1? atof(argv[1]) : 10.0;
  buildshapes();
  for(int i=0;i<9;i++){ bestv[i]=-1; soln[i]=0; }
  int ord[9]={5,4,3,6,2,7,0,0,0};
  int nOrd=6;
  for(int k=0;k<nOrd;k++){
    H=ord[k];
    double el=(double)(clock()-t0)/CLOCKS_PER_SEC;
    if(el>total*0.90) { fprintf(stderr,"skip H=%d (time %.2f)\n",H,el); continue; }
    W=WMAX; FULL=1<<H;
    long sz=(long)(W+1)*FULL*FULL*FULL;
    memo=(signed char*)malloc(sz);
    if(!memo){ fprintf(stderr,"alloc fail H=%d\n",H); continue; }
    memset(memo,-128,sz);
    nodes=0; timedout=0;
    tlim = total*0.85 - el + el; /* absolute-ish */
    tlim = total*0.85;
    outn=0;
    int v=f(0,0,0,0,1);
    double el2=(double)(clock()-t0)/CLOCKS_PER_SEC;
    if(timedout){ fprintf(stderr,"H=%d TIMEOUT nodes=%ld t=%.2f\n",H,nodes,el2); }
    else {
      bestv[H]=v; soln[H]=outn;
      memcpy(solc[H],outc,sizeof(int)*80*14);
      fprintf(stderr,"H=%d best=%d pieces_out=%d nodes=%ld t=%.2f\n",H,v,outn,nodes,el2);
      /* write current best assembly */
      writepieces("solution.txt");
    }
    free(memo); memo=NULL;
  }
  /* final assembly with whatever we have */
  writepieces("solution.txt");
  fprintf(stderr,"done t=%.2f\n",(double)(clock()-t0)/CLOCKS_PER_SEC);
  return 0;
}

static void writepieces(const char* fn){
  int dp[48], ch[48];
  for(int i=0;i<=47;i++){ dp[i]=-1000000; ch[i]=-1; }
  dp[0]=0;
  for(int s=1;s<=47;s++){
    for(int h=1;h<=7;h++){
      if(h>s) continue;
      int bv;
      if(h==1) bv=0;
      else if(bestv[h]>=0) bv=bestv[h];
      else continue;
      if(dp[s-h]>-100000 && dp[s-h]+bv>dp[s]){ dp[s]=dp[s-h]+bv; ch[s]=h; }
    }
  }
  FILE*f=fopen(fn,"w");
  int total=0;
  int s=47;
  int yoff=0;
  int heights[48], nh=0;
  while(s>0){ int h=ch[s]; if(h<0) break; heights[nh++]=h; s-=h; }
  for(int i=0;i<nh;i++){
    int h=heights[i];
    if(h==1){ yoff+=1; continue; }
    for(int p=0;p<soln[h];p++){
      for(int t=0;t<7;t++) fprintf(f,"%d %d ",solc[h][p][2*t],solc[h][p][2*t+1]+yoff);
      fprintf(f,"\n");
      total++;
    }
    yoff+=h;
  }
  fclose(f);
  fprintf(stderr,"assembled %d pieces, heights:",total);
  for(int i=0;i<nh;i++) fprintf(stderr," %d",heights[i]);
  fprintf(stderr,"\n");
}
