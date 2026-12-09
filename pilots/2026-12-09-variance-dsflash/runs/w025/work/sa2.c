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
static int triples[NT][3];
static int cur;

static unsigned long long st;
static inline unsigned long long rnd(void){ st^=st<<13; st^=st>>7; st^=st<<17; return st; }
static inline int rndint(int n){ return (int)(rnd()%(unsigned long long)n); }

static int build(void){
  memset(cnt,0,sizeof cnt);
  int s=0;
  for(int t=0;t<NT;t++){
    int i=triples[t][0],j=triples[t][1],l=triples[t][2];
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

static inline int cell_apply(int r,int c,int nv){
  int ov=M[r][c];
  if(nv==ov) return 0;
  int n=0,delta=0;
  int ts[128],po[128],pn[128];
  for(int j=0;j<COLS;j++){
    if(j==c) continue;
    for(int l=j+1;l<COLS;l++){
      if(l==c) continue;
      int a,b,cc;
      if(c<j){a=c;b=j;cc=l;} else if(c<l){a=j;b=c;cc=l;} else {a=j;b=l;cc=c;}
      int old=9*M[r][a]+3*M[r][b]+M[r][cc];
      int w=(c==a)?9:((c==b)?3:1);
      int nw=old+(nv-ov)*w;
      int tt=tidx[a][b][cc];
      delta += (cnt[tt][nw]==0)-(cnt[tt][old]==1);
      ts[n]=tt;po[n]=old;pn[n]=nw;n++;
    }
  }
  for(int k=0;k<n;k++){cnt[ts[k]][po[k]]--;cnt[ts[k]][pn[k]]++;}
  M[r][c]=nv;
  return delta;
}

static void init_gf3(int nlin,int extra_mode){
  int vecs[32][3]; int nv=0;
  for(int a=0;a<3;a++)for(int b=0;b<3;b++)for(int c=0;c<3;c++){
    if(a==0&&b==0&&c==0) continue;
    int f=a?a:(b?b:c);
    if(f!=1) continue;
    vecs[nv][0]=a;vecs[nv][1]=b;vecs[nv][2]=c;nv++;
  }
  for(int r=0;r<ROWS;r++){
    int x,y,z;
    if(r<27){ x=r%3; y=(r/3)%3; z=(r/9)%3; }
    else { x=rndint(3); y=rndint(3); z=rndint(3); }
    for(int c=0;c<COLS;c++){
      if(c<nlin){
        int v=vecs[c%nv][0]*x+vecs[c%nv][1]*y+vecs[c%nv][2]*z;
        M[r][c]=(v%3+3)%3;
      } else if(extra_mode==1){
        /* quadratics with linear part */
        int k=c-nlin;
        if(k==0) M[r][c]=(x*y+z)%3;
        else if(k==1) M[r][c]=(y*z+x)%3;
        else M[r][c]=(x*z+y)%3;
      } else M[r][c]=rndint(3);
    }
  }
}

static void polish(const char*out,int*best){
  int improved=1;
  while(improved){
    improved=0;
    for(int r=0;r<ROWS;r++)for(int c=0;c<COLS;c++){
      int ov=M[r][c]; int bd=0,bv=ov;
      for(int v=0;v<3;v++){ if(v==ov) continue;
        int d=cell_apply(r,c,v); cell_apply(r,c,ov);
        if(d>bd){bd=d;bv=v;}
      }
      if(bd>0){ cur+=cell_apply(r,c,bv); improved=1; if(cur>*best){*best=cur; save(out);} }
    }
  }
}

int main(int argc,char**argv){
  unsigned long long seed=strtoull(argv[1],0,10);
  st=seed*2654435761ull+88172645463325252ull; if(!st) st=12345;
  int init=atoi(argv[2]);
  double tlim=atof(argv[3]);
  const char*out=argv[4];
  int Lh=atoi(argv[5]);
  int pB=atoi(argv[6]); /* percent of type-B moves */

  int t=0;
  for(int i=0;i<COLS;i++)for(int j=i+1;j<COLS;j++)for(int l=j+1;l<COLS;l++){
    tidx[i][j][l]=t; triples[t][0]=i; triples[t][1]=j; triples[t][2]=l; t++;
  }

  if(init==1) init_gf3(COLS,0);
  else if(init==2) init_gf3(13,1);
  else if(init==3) init_gf3(13,0);
  else for(int r=0;r<ROWS;r++)for(int c=0;c<COLS;c++) M[r][c]=rndint(3);

  cur=build();
  int best=cur;
  save(out);
  fprintf(stderr,"init %d\n",cur);

  int *hist=malloc(sizeof(int)*Lh);
  for(int i=0;i<Lh;i++) hist[i]=cur;
  int hi=0;
  long long it=0;
  clock_t t0=clock();
  while(((double)(clock()-t0))/CLOCKS_PER_SEC<tlim){
    it++;
    if(rndint(100)>=pB){
      int r=rndint(ROWS),c=rndint(COLS),nv=rndint(3);
      int ov=M[r][c]; if(nv==ov) continue;
      int d=cell_apply(r,c,nv);
      if(d>=0 || cur+d>=hist[hi]){ cur+=d; if(cur>best){best=cur; save(out);} }
      else cell_apply(r,c,ov);
    } else {
      int tt=rndint(NT);
      int miss[27],nm=0;
      for(int p=0;p<27;p++) if(cnt[tt][p]==0) miss[nm++]=p;
      if(nm==0) continue;
      int p=miss[rndint(nm)];
      int a=p/9,b=(p/3)%3,c=p%3;
      int r=rndint(ROWS);
      int i=triples[tt][0],j=triples[tt][1],l=triples[tt][2];
      int oi=M[r][i],oj=M[r][j],ol=M[r][l];
      int d=0;
      d+=cell_apply(r,i,a); d+=cell_apply(r,j,b); d+=cell_apply(r,l,c);
      if(d>=0 || cur+d>=hist[hi]){ cur+=d; if(cur>best){best=cur; save(out);} }
      else { cell_apply(r,l,ol); cell_apply(r,j,oj); cell_apply(r,i,oi); }
    }
    hist[hi]=cur; hi++; if(hi>=Lh) hi=0;
  }
  fprintf(stderr,"iters %lld best %d\n",it,best);
  polish(out,&best);
  fprintf(stderr,"polished %d\n",best);
  save(out);
  printf("%d\n",best);
  return 0;
}
