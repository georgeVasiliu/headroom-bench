#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <time.h>

#define N 47
#define NN 2209
typedef uint64_t u64;

static int NO;
static int off[8][7][2];

static u64 board[N];
static int npl;
static int plS[400], plX[400], plY[400];

static inline uint32_t rnd(uint32_t *s){ *s^=*s<<13; *s^=*s>>17; *s^=*s<<5; return *s; }

static void gen_orient(void){
  int base[7][2]={{0,0},{0,1},{0,2},{0,3},{1,1},{2,0},{2,1}};
  static int seen[8][7][2]; int cnt=0;
  for(int r=0;r<4;r++) for(int m=0;m<2;m++){
    int c[7][2];
    for(int i=0;i<7;i++){
      int x=base[i][0], y=base[i][1];
      for(int k=0;k<r;k++){int t=x; x=y; y=-t;}
      if(m) x=-x;
      c[i][0]=x; c[i][1]=y;
    }
    int mx=1000,my=1000;
    for(int i=0;i<7;i++){ if(c[i][0]<mx)mx=c[i][0]; if(c[i][1]<my)my=c[i][1];}
    for(int i=0;i<7;i++){c[i][0]-=mx;c[i][1]-=my;}
    for(int i=0;i<7;i++)for(int j=i+1;j<7;j++){
      if(c[j][1]<c[i][1]||(c[j][1]==c[i][1]&&c[j][0]<c[i][0])){int t0=c[i][0],t1=c[i][1];c[i][0]=c[j][0];c[i][1]=c[j][1];c[j][0]=t0;c[j][1]=t1;}
    }
    int dup=0;
    for(int k=0;k<cnt;k++){int eq=1;for(int i=0;i<7;i++)if(seen[k][i][0]!=c[i][0]||seen[k][i][1]!=c[i][1]){eq=0;break;} if(eq){dup=1;break;}}
    if(!dup){ for(int i=0;i<7;i++){seen[cnt][i][0]=c[i][0];seen[cnt][i][1]=c[i][1];} cnt++;}
  }
  NO=cnt;
  memcpy(off,seen,sizeof(int)*8*7*2);
}

static inline void do_place(int s,int ox,int oy){
  for(int k=0;k<7;k++) board[oy+off[s][k][1]] |= (u64)1<<(ox+off[s][k][0]);
  plS[npl]=s; plX[npl]=ox; plY[npl]=oy; npl++;
}
static inline void undo_place(void){
  npl--; int s=plS[npl],ox=plX[npl],oy=plY[npl];
  for(int k=0;k<7;k++) board[oy+off[s][k][1]] &= ~((u64)1<<(ox+off[s][k][0]));
}

static int score_of(int mode,int s,int ox,int oy,uint32_t*rs){
  int sc=0;
  if(mode==0) return (int)(rnd(rs)&1023);
  for(int k=0;k<7;k++){
    int px=ox+off[s][k][0], py=oy+off[s][k][1];
    int nx[4]={px+1,px-1,px,px}, ny[4]={py,py,py+1,py-1};
    for(int q=0;q<4;q++){
      int a=nx[q],b=ny[q];
      if(a<0||a>=N||b<0||b>=N) sc+=2;
      else if(board[b]>>a&1) sc+=2;
    }
  }
  if(mode>=2){
    /* penalty for free cells left with too few free neighbours */
    for(int k=0;k<7;k++){
      int px=ox+off[s][k][0], py=oy+off[s][k][1];
      int nx[4]={px+1,px-1,px,px}, ny[4]={py,py,py+1,py-1};
      for(int q=0;q<4;q++){
        int a=nx[q],b=ny[q];
        if(a<0||a>=N||b<0||b>=N) continue;
        if(board[b]>>a&1) continue;
        int free_nb=0;
        int mx[4]={a+1,a-1,a,a}, my[4]={b,b,b+1,b-1};
        for(int z=0;z<4;z++){
          int u=mx[z],v=my[z];
          if(u<0||u>=N||v<0||v>=N) continue;
          if(!(board[v]>>u&1)) free_nb++;
        }
        if(free_nb==0) sc-=12;
        else if(free_nb==1) sc-=5;
        else if(free_nb==2) sc-=1;
      }
    }
  }
  if(mode==3){
    /* extra: prefer keeping current row filled */
    for(int k=0;k<7;k++){
      int px=ox+off[s][k][0], py=oy+off[s][k][1];
      sc += (py==oy+0)?0:0;
      (void)px;
    }
  }
  return sc;
}

/* greedy fill over region [x0..x1]x[y0..y1], row major */
static void greedy(int x0,int y0,int x1,int y1,int mode,uint32_t*rs){
  for(int y=y0;y<=y1;y++) for(int x=x0;x<=x1;x++){
    if(board[y]>>x&1) continue;
    int bs=-1,bx=0,by=0,bsc=-1000000,cnt=0;
    for(int s=0;s<NO;s++) for(int i=0;i<7;i++){
      int ox=x-off[s][i][0], oy=y-off[s][i][1];
      int ok=1;
      for(int k=0;k<7;k++){
        int px=ox+off[s][k][0], py=oy+off[s][k][1];
        if(px<0||px>=N||py<0||py>=N){ok=0;break;}
        if(board[py]>>px&1){ok=0;break;}
      }
      if(!ok) continue;
      int sc=score_of(mode,s,ox,oy,rs);
      cnt++;
      if(sc>bsc){bsc=sc;bs=s;bx=ox;by=oy;}
      else if(sc==bsc && (int)(rnd(rs)%(uint32_t)cnt)==0){bs=s;bx=ox;by=oy;}
    }
    if(bs>=0) do_place(bs,bx,by);
  }
}

static int bestS[400],bestX[400],bestY[400],bestN;

static void save_best(const char*path){
  FILE*f=fopen(path,"w");
  if(!f)return;
  for(int p=0;p<bestN;p++){
    int s=bestS[p],ox=bestX[p],oy=bestY[p];
    for(int k=0;k<7;k++) fprintf(f,"%d %d ",ox+off[s][k][0],oy+off[s][k][1]);
    fprintf(f,"\n");
  }
  fclose(f);
}

int main(int argc,char**argv){
  gen_orient();
  int mode = argc>1?atoi(argv[1]):2;
  double secs = argc>2?atof(argv[2]):10.0;
  uint32_t seed = argc>3?(uint32_t)atoi(argv[3]):12345;
  const char*outp = argc>4?argv[4]:"/work/best.txt";
  uint32_t rs=seed*2654435761u+1; if(!rs)rs=1;
  clock_t t0=clock();
  bestN=-1;
  long iters=0;
  /* phase 1: restarts */
  while(1){
    double el=(double)(clock()-t0)/CLOCKS_PER_SEC;
    if(el>secs*0.35) break;
    npl=0; memset(board,0,sizeof(board));
    greedy(0,0,N-1,N-1,mode,&rs);
    if(npl>bestN){
      bestN=npl; memcpy(bestS,plS,sizeof(int)*npl); memcpy(bestX,plX,sizeof(int)*npl); memcpy(bestY,plY,sizeof(int)*npl);
    }
    iters++;
  }
  fprintf(stderr,"phase1 best=%d iters=%ld\n",bestN,iters);
  /* phase 2: ruin & recreate */
  int curS[400],curX[400],curY[400],curN;
  curN=bestN; memcpy(curS,bestS,sizeof(int)*bestN); memcpy(curX,bestX,sizeof(int)*bestN); memcpy(curY,bestY,sizeof(int)*bestN);
  long acc=0,tot=0;
  while(1){
    double el=(double)(clock()-t0)/CLOCKS_PER_SEC;
    if(el>secs) break;
    int W=6+(int)(rnd(&rs)%12), H=6+(int)(rnd(&rs)%12);
    int x0=(int)(rnd(&rs)%(uint32_t)(N-W+1)), y0=(int)(rnd(&rs)%(uint32_t)(N-H+1));
    int x1=x0+W-1,y1=y0+H-1;
    /* keep pieces not intersecting window */
    int m=0;
    for(int p=0;p<curN;p++){
      int s=curS[p],ox=curX[p],oy=curY[p],hit=0;
      for(int k=0;k<7;k++){
        int px=ox+off[s][k][0], py=oy+off[s][k][1];
        if(px>=x0&&px<=x1&&py>=y0&&py<=y1){hit=1;break;}
      }
      if(!hit){curS[m]=s;curX[m]=ox;curY[m]=oy;m++;}
    }
    curN=m; npl=0; memset(board,0,sizeof(board));
    for(int p=0;p<curN;p++) do_place(curS[p],curX[p],curY[p]);
    greedy(x0,y0,x1,y1,mode,&rs);
    curN=npl; memcpy(curS,plS,sizeof(int)*curN); memcpy(curX,plX,sizeof(int)*curN); memcpy(curY,plY,sizeof(int)*curN);
    tot++;
    if(curN>=bestN){
      if(curN>bestN){ fprintf(stderr,"new best %d (t=%.1f)\n",curN,el); }
      bestN=curN; memcpy(bestS,curS,sizeof(int)*curN); memcpy(bestX,curX,sizeof(int)*curN); memcpy(bestY,curY,sizeof(int)*curN);
      save_best(outp);
      acc++;
    }
  }
  fprintf(stderr,"final best=%d iters=%ld acc=%ld\n",bestN,iters,acc);
  save_best(outp);
  return 0;
}
