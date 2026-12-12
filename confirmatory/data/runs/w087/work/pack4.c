#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <time.h>
#include <math.h>

#define N 47
typedef uint64_t u64;
#define FULLM ((1ULL<<N)-1)

static int NO;
static int off[8][7][2];
static u64 board[N];
static u64 dead[N];
static int npl;
static int plS[600], plX[600], plY[600];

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
  NO=cnt; memcpy(off,seen,sizeof(int)*8*7*2);
}

static inline void do_place(int s,int ox,int oy){
  for(int k=0;k<7;k++) board[oy+off[s][k][1]] |= 1ULL<<(ox+off[s][k][0]);
  plS[npl]=s; plX[npl]=ox; plY[npl]=oy; npl++;
}

static int score_of(int mode,int s,int ox,int oy,uint32_t*rs){
  if(mode==0) return (int)(rnd(rs)&1023);
  int sc=0;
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
    for(int k=0;k<7;k++){
      int px=ox+off[s][k][0], py=oy+off[s][k][1];
      int nx[4]={px+1,px-1,px,px}, ny[4]={py,py,py+1,py-1};
      for(int q=0;q<4;q++){
        int a=nx[q],b=ny[q];
        if(a<0||a>=N||b<0||b>=N) continue;
        if(board[b]>>a&1) continue;
        int fn=0;
        int mx[4]={a+1,a-1,a,a}, my[4]={b,b,b+1,b-1};
        for(int z=0;z<4;z++){
          int u=mx[z],v=my[z];
          if(u<0||u>=N||v<0||v>=N) continue;
          if(!(board[v]>>u&1)) fn++;
        }
        if(fn==0) sc-=12; else if(fn==1) sc-=5; else if(fn==2) sc-=1;
      }
    }
  }
  return sc;
}

static int opts(int x,int y,int mode,uint32_t*rs,int*bs,int*bx,int*by){
  int cnt=0,bsc=-1000000;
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
    if(sc>bsc){bsc=sc;*bs=s;*bx=ox;*by=oy;}
    else if(sc==bsc && (int)(rnd(rs)%(uint32_t)cnt)==0){*bs=s;*bx=ox;*by=oy;}
  }
  return cnt;
}

static void greedy2(int mode,uint32_t*rs,int cap){
  memset(dead,0,sizeof(dead));
  for(;;){
    int r0=-1;
    for(int y=0;y<N;y++){ if((board[y]|dead[y])!=FULLM){r0=y;break;} }
    if(r0<0) break;
    int bestcnt=100000,bx=-1,by=-1,bs=-1,bo=0,bo2=0;
    int examined=0;
    for(int y=r0;y<N&&examined<cap;y++){
      u64 fr = (~(board[y]|dead[y])) & FULLM;
      while(fr && examined<cap){
        int x=__builtin_ctzll(fr); fr&=fr-1;
        examined++;
        int s2=0,ox=0,oy=0;
        int c=opts(x,y,mode,rs,&s2,&ox,&oy);
        if(c==0){ dead[y]|=1ULL<<x; }
        else if(c<bestcnt){bestcnt=c;bx=x;by=y;bs=s2;bo=ox;bo2=oy;}
      }
    }
    if(bx<0) break;
    do_place(bs,bo,bo2);
  }
}

static double temp=1.2;
static int bestS[600],bestX[600],bestY[600],bestN;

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

/* read a solution file: lines of 14 ints; recover shape+offset by matching normalized cell sets */
static int load(const char*path){
  FILE*f=fopen(path,"r"); if(!f) return -1;
  char line[4096]; npl=0; memset(board,0,sizeof(board));
  while(fgets(line,sizeof(line),f)){
    int v[14],k=0; char*p=line;
    while(k<14){ while(*p&&(*p<'0'||*p>'9'))p++; if(!*p)break; v[k++]=strtol(p,&p,10);}    
    if(k<14) continue;
    int cells[7][2];
    int mx=1000,my=1000;
    for(int i=0;i<7;i++){cells[i][0]=v[2*i];cells[i][1]=v[2*i+1]; if(cells[i][0]<mx)mx=cells[i][0]; if(cells[i][1]<my)my=cells[i][1];}
    int nrm[7][2];
    for(int i=0;i<7;i++){nrm[i][0]=cells[i][0]-mx;nrm[i][1]=cells[i][1]-my;}
    int found=-1;
    for(int s=0;s<NO&&found<0;s++){
      int ok=1;
      for(int i=0;i<7;i++){int m=0;for(int j=0;j<7;j++) if(off[s][j][0]==nrm[i][0]&&off[s][j][1]==nrm[i][1]){m=1;break;} if(!m){ok=0;break;}}
      if(ok) found=s;
    }
    if(found<0){ fclose(f); return -2; }
    do_place(found,mx,my);
  }
  fclose(f);
  return npl;
}

int main(int argc,char**argv){
  gen_orient();
  const char*inp = argc>1?argv[1]:"/work/periodic.txt";
  const char*outp = argc>2?argv[2]:"/work/best3.txt";
  double secs = argc>3?atof(argv[3]):20.0;
  uint32_t seed = argc>4?(uint32_t)atoi(argv[4]):1;
  int mode = argc>5?atoi(argv[5]):1;
  int cap = argc>6?atoi(argv[6]):40;
  if(argc>7) temp=atof(argv[7]);
  uint32_t rs=seed*2654435761u+1; if(!rs)rs=1;
  int n=load(inp);
  if(n<0){ fprintf(stderr,"load fail %d\n",n); return 1; }
  bestN=n; memcpy(bestS,plS,sizeof(int)*n); memcpy(bestX,plX,sizeof(int)*n); memcpy(bestY,plY,sizeof(int)*n);
  fprintf(stderr,"loaded %d\n",n);
  save_best(outp);
  clock_t t0=clock();
  int curS[600],curX[600],curY[600],curN;
  curN=bestN; memcpy(curS,bestS,sizeof(int)*bestN); memcpy(curX,bestX,sizeof(int)*bestN); memcpy(curY,bestY,sizeof(int)*bestN);
  long tot=0;
  double lastimp=0;
  while(1){
    double el=(double)(clock()-t0)/CLOCKS_PER_SEC;
    if(el>secs) break;
    int x0,y0,x1,y1;
    uint32_t t=rnd(&rs)%3;
    if(t==0){ /* horizontal band */
      int h=4+(int)(rnd(&rs)%10);
      y0=(int)(rnd(&rs)%(uint32_t)(N-h+1)); y1=y0+h-1; x0=0; x1=N-1;
    } else if(t==1){ /* window */
      int W=7+(int)(rnd(&rs)%12), Hh=7+(int)(rnd(&rs)%12);
      x0=(int)(rnd(&rs)%(uint32_t)(N-W+1)); y0=(int)(rnd(&rs)%(uint32_t)(N-Hh+1));
      x1=x0+W-1; y1=y0+Hh-1;
    } else { /* vertical band */
      int w=4+(int)(rnd(&rs)%10);
      x0=(int)(rnd(&rs)%(uint32_t)(N-w+1)); x1=x0+w-1; y0=0; y1=N-1;
    }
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
    greedy2(mode,&rs,cap);
    curN=npl; memcpy(curS,plS,sizeof(int)*curN); memcpy(curX,plX,sizeof(int)*curN); memcpy(curY,plY,sizeof(int)*curN);
    tot++;
    if(curN>bestN){
      bestN=curN; memcpy(bestS,curS,sizeof(int)*curN); memcpy(bestX,curX,sizeof(int)*curN); memcpy(bestY,curY,sizeof(int)*curN);
      fprintf(stderr,"best %d (t=%.1f)\n",curN,el); save_best(outp); lastimp=el;
    } else if(curN<bestN){
      double T=temp;
      double p=exp(-(double)(bestN-curN)/T);
      double u=(double)(rnd(&rs)%1000000)/1000000.0;
      if(u>=p){
        curN=bestN; memcpy(curS,bestS,sizeof(int)*bestN); memcpy(curX,bestX,sizeof(int)*bestN); memcpy(curY,bestY,sizeof(int)*bestN);
      }
    }
  }
  fprintf(stderr,"final best=%d tot=%ld\n",bestN,tot);
  save_best(outp);
  return 0;
}
