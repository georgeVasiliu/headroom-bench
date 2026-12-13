#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>

#define ROWS 31
#define COLS 16
#define NT 560

static int M[ROWS][COLS];
static int cnt[NT][27];
static int tidx[COLS][COLS][COLS];

static unsigned long long st;
static inline unsigned long long rnd(void){ st^=st<<13; st^=st>>7; st^=st<<17; return st; }
static inline int rndint(int n){ return (int)(rnd()%(unsigned long long)n); }

static int build(void){
  memset(cnt,0,sizeof cnt);
  int s=0;
  for(int i=0;i<COLS;i++)for(int j=i+1;j<COLS;j++)for(int l=j+1;l<COLS;l++){
    int t=tidx[i][j][l];
    int seen=0;
    for(int r=0;r<ROWS;r++){
      int p=9*M[r][i]+3*M[r][j]+M[r][l];
      if(cnt[t][p]==0) seen++;
      cnt[t][p]++;
    }
    s+=seen;
  }
  return s;
}

static void save(const char*path){
  FILE*f=fopen(path,"w");
  for(int r=0;r<ROWS;r++){
    for(int c=0;c<COLS;c++){ if(c) fputc(' ',f); fputc('0'+M[r][c],f); }
    fputc('\n',f);
  }
  fclose(f);
}

/* GF(3)^3 init */
static void init_gf3(int ncols_linear){
  /* rows 0..26 : (x,y,z) base3 ; remaining rows random */
  int vecs[32][3];
  int nv=0;
  for(int a=0;a<3;a++)for(int b=0;b<3;b++)for(int c=0;c<3;c++){
    if(a==0&&b==0&&c==0) continue;
    /* keep only canonical representatives: first nonzero coord ==1 */
    int f = a? a : (b? b : c);
    if(f!=1) continue;
    vecs[nv][0]=a;vecs[nv][1]=b;vecs[nv][2]=c;nv++;
  }
  /* nv should be 13 */
  int use[COLS];
  for(int c=0;c<COLS;c++) use[c]= c<ncols_linear ? (c%nv) : -1;
  for(int r=0;r<ROWS;r++){
    int x,y,z;
    if(r<27){ x=r%3; y=(r/3)%3; z=(r/9)%3; }
    else { x=rndint(3); y=rndint(3); z=rndint(3); }
    for(int c=0;c<COLS;c++){
      if(use[c]>=0){
        int v=vecs[use[c]][0]*x+vecs[use[c]][1]*y+vecs[use[c]][2]*z;
        M[r][c]=v%3;
      } else M[r][c]=rndint(3);
    }
  }
}

int main(int argc,char**argv){
  unsigned long long seed = strtoull(argv[1],0,10);
  st = seed*2654435761u + 88172645463325252ull; if(!st) st=12345;
  int init=atoi(argv[2]);
  double tlim=atof(argv[3]);
  const char*out=argv[4];
  int Lh=atoi(argv[5]);

  int t=0;
  for(int i=0;i<COLS;i++)for(int j=i+1;j<COLS;j++)for(int l=j+1;l<COLS;l++) tidx[i][j][l]=t++;

  if(init==1){ init_gf3(COLS); }
  else if(init==2){ init_gf3(13); }
  else {
    for(int r=0;r<ROWS;r++)for(int c=0;c<COLS;c++) M[r][c]=rndint(3);
  }

  int cur=build();
  int best=cur;
  save(out);
  fprintf(stderr,"init score %d\n",cur);

  int *hist=malloc(sizeof(int)*Lh);
  for(int i=0;i<Lh;i++) hist[i]=cur;
  int hi=0;
  int ts[128],po[128],pn[128];
  long long it=0;
  clock_t t0=clock();
  while(((double)(clock()-t0))/CLOCKS_PER_SEC < tlim){
    it++;
    int r=rndint(ROWS), c=rndint(COLS), nv=rndint(3);
    int ov=M[r][c]; if(nv==ov) continue;
    int n=0, delta=0;
    for(int j=0;j<COLS;j++){
      if(j==c) continue;
      for(int l=j+1;l<COLS;l++){
        if(l==c) continue;
        int a,b,cc;
        if(c<j){a=c;b=j;cc=l;} else if(c<l){a=j;b=c;cc=l;} else {a=j;b=l;cc=c;}
        int old = 9*M[r][a]+3*M[r][b]+M[r][cc];
        int w = (c==a)?9:((c==b)?3:1);
        int nw = old + (nv-ov)*w;
        int tt=tidx[a][b][cc];
        delta += (cnt[tt][nw]==0) - (cnt[tt][old]==1);
        ts[n]=tt; po[n]=old; pn[n]=nw; n++;
      }
    }
    int accept = (delta>=0) || (cur+delta >= hist[hi]);
    if(accept){
      for(int k=0;k<n;k++){ cnt[ts[k]][po[k]]--; cnt[ts[k]][pn[k]]++; }
      M[r][c]=nv; cur+=delta;
      if(cur>best){ best=cur; save(out); }
    }
    hist[hi]=cur; hi++; if(hi>=Lh) hi=0;
  }
  fprintf(stderr,"iters %lld best %d\n",it,best);
  save(out);
  printf("%d\n",best);
  return 0;
}
