#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#define W 47
#define H 47
#define N (W*H)
#define MAXP 8
#define MAXPIECES (N/7+2)

static int no;                 /* number of distinct orientations */
static int offx[MAXP][7], offy[MAXP][7];
static int plist[N][MAXP];     /* orientation ids valid at cell i */
static int npl[N];
static int plcell[N][MAXP][7]; /* cell indices */
static unsigned char cov[N];
static int U;
static int path[MAXPIECES][7];
static int pathlen;
static long long nodes;
static double tlimit;
static int found;
static unsigned char vis[N];
static int stk[N];

static double now(void){ return (double)clock()/CLOCKS_PER_SEC; }

/* piece cells */
static int PX[7]={0,0,0,0,1,2,2};
static int PY[7]={0,1,2,3,1,0,1};

static int normset(int *sx,int *sy,int *ox,int *oy,int *outx,int *outy){
  int i,j,ok;
  int mx=99,my=99;
  for(i=0;i<7;i++){ if(sx[i]<mx)mx=sx[i]; if(sy[i]<my)my=sy[i]; }
  for(i=0;i<7;i++){ sx[i]-=mx; sy[i]-=my; }
  /* sort by (y,x) */
  for(i=0;i<6;i++)for(j=i+1;j<7;j++){
    if(sy[j]<sy[i]||(sy[j]==sy[i]&&sx[j]<sx[i])){
      int t=sx[i];sx[i]=sx[j];sx[j]=t; t=sy[i];sy[i]=sy[j];sy[j]=t;
    }
  }
  return 0;
}

static int same(int*a,int*b,int*c,int*d){int i;for(i=0;i<7;i++)if(a[i]!=c[i]||b[i]!=d[i])return 0;return 1;}

static void genori(void){
  int sx[8][7], sy[8][7];
  int cnt=0, i,j,r,m;
  int cx[7],cy[7];
  for(m=0;m<2;m++){
    for(r=0;r<4;r++){
      for(i=0;i<7;i++){
        int x=PX[i], y=PY[i];
        if(m) x=-x;
        for(j=0;j<r;j++){ int t=x; x=y; y=-t; }
        cx[i]=x; cy[i]=y;
      }
      normset(cx,cy,0,0,0,0);
      int dup=0;
      for(j=0;j<cnt;j++) if(same(cx,cy,sx[j],sy[j])) {dup=1;break;}
      if(!dup){ for(i=0;i<7;i++){sx[cnt][i]=cx[i];sy[cnt][i]=cy[i];} cnt++; }
    }
  }
  no=cnt;
  for(i=0;i<no;i++)for(j=0;j<7;j++){offx[i][j]=sx[i][j];offy[i][j]=sy[i][j];}
  printf("orientations=%d\n",no);
  for(i=0;i<no;i++){ for(j=0;j<7;j++)printf("(%d,%d)",offx[i][j],offy[i][j]); printf("\n"); }
}

static void precompute(void){
  int i,x,y,o,k;
  for(i=0;i<N;i++){
    x=i%W; y=i/W; npl[i]=0;
    for(o=0;o<no;o++){
      int ok=1;
      for(k=0;k<7;k++){ int nx=x+offx[o][k], ny=y+offy[o][k];
        if(nx<0||nx>=W||ny<0||ny>=H){ok=0;break;} }
      if(!ok) continue;
      for(k=0;k<7;k++) plcell[i][npl[i]][k]=(y+offy[o][k])*W+(x+offx[o][k]);
      plist[i][npl[i]]=o;
      npl[i]++;
    }
  }
}

static int need_holes(void){
  int needed=0,i;
  memset(vis,0,N);
  for(i=0;i<N;i++){
    if(cov[i]||vis[i]) continue;
    int top=0; stk[top++]=i; vis[i]=1; int a=0;
    while(top){
      int c=stk[--top]; a++;
      int x=c%W,y=c/W;
      if(x>0){int d=c-1; if(!cov[d]&&!vis[d]){vis[d]=1;stk[top++]=d;}}
      if(x<W-1){int d=c+1; if(!cov[d]&&!vis[d]){vis[d]=1;stk[top++]=d;}}
      if(y>0){int d=c-W; if(!cov[d]&&!vis[d]){vis[d]=1;stk[top++]=d;}}
      if(y<H-1){int d=c+W; if(!cov[d]&&!vis[d]){vis[d]=1;stk[top++]=d;}}
    }
    needed += a%7;
  }
  return needed;
}

static void emit(int placed){
  FILE*f=fopen("/work/c/out.txt","w");
  int p,k;
  for(p=0;p<placed;p++){
    for(k=0;k<7;k++){
      int c=path[p][k];
      fprintf(f,"%d %d%s",c%W,c/W,(k==6)?"\n":" ");
    }
  }
  fclose(f);
  printf("FOUND %d pieces, nodes=%lld, time=%.2f\n",placed,nodes,now());
  fflush(stdout);
}

static int dfs(int start,int holesLeft,int placed){
  if(found) return 1;
  nodes++;
  if((nodes&255)==0 && now()>tlimit) return 0;
  int i=start;
  while(i<N && cov[i]) i++;
  if(i==N){ emit(placed); found=1; return 1; }
  if((U%7)>holesLeft) return 0;
  if((nodes&15)==0 && need_holes()>holesLeft) return 0;
  int n=npl[i], t;
  for(t=0;t<n;t++){
    int*o=plcell[i][t];
    int k,ok=1;
    for(k=1;k<7;k++) if(cov[o[k]]){ok=0;break;}
    if(!ok) continue;
    for(k=0;k<7;k++) cov[o[k]]=1;
    U-=7;
    for(k=0;k<7;k++) path[placed][k]=o[k];
    if(dfs(i+1,holesLeft,placed+1)) return 1;
    U+=7;
    for(k=0;k<7;k++) cov[o[k]]=0;
  }
  if(holesLeft>0){
    cov[i]=1; U--;
    if(dfs(i+1,holesLeft-1,placed)) return 1;
    cov[i]=0; U++;
  }
  return 0;
}

int main(int argc,char**argv){
  double tl = argc>1?atof(argv[1]):10.0;
  tlimit=tl;
  genori();
  precompute();
  int i; long long tot=0; for(i=0;i<N;i++) tot+=npl[i];
  printf("total placements=%lld\n",tot);
  memset(cov,0,N); U=N; pathlen=0; nodes=0; found=0;
  int r=dfs(0,4,0);
  printf("dfs returned %d nodes=%lld time=%.2f\n",r,nodes,now());
  return 0;
}
