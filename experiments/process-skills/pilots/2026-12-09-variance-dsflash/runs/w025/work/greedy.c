#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#define ROWS 31
#define COLS 16
#define NT 560

static int M[ROWS][COLS];
static int cnt[NT][27];
static int tidx[COLS][COLS][COLS];
static int triples[NT][3];
static unsigned long long st;
static inline unsigned long long rnd(void){ st^=st<<13; st^=st>>7; st^=st<<17; return st; }
static inline int rndint(int n){ return (int)(rnd()%(unsigned long long)n); }

static void save(const char*path){
  FILE*f=fopen(path,"w");
  for(int r=0;r<ROWS;r++){
    for(int c=0;c<COLS;c++){ if(c) fputc(' ',f); fputc('0'+M[r][c],f); }
    fputc('\n',f);
  }
  fclose(f);
}

/* gain of setting row buf[c]=v : number of newly covered (triple,pattern) for row r given cnt */
static inline int gain(int *buf,int c,int v,int r){
  int g=0;
  int ov=buf[c];
  if(ov==v) return 0;
  for(int j=0;j<COLS;j++){
    if(j==c) continue;
    for(int l=j+1;l<COLS;l++){
      if(l==c) continue;
      int a,b,cc;
      if(c<j){a=c;b=j;cc=l;} else if(c<l){a=j;b=c;cc=l;} else {a=j;b=l;cc=c;}
      int old=9*buf[a]+3*buf[b]+buf[cc];
      int w=(c==a)?9:((c==b)?3:1);
      int nw=old+(v-ov)*w;
      int tt=tidx[a][b][cc];
      g += (cnt[tt][nw]==0) - (cnt[tt][old]==1 && 0);
      (void)r;
    }
  }
  return g;
}

static int score_of_buf(int*buf,int r){
  int g=0;
  for(int j=0;j<COLS;j++)for(int l=j+1;l<COLS;l++)for(int m=l+1;m<COLS;m++){
    int tt=tidx[j][l][m];
    int p=9*buf[j]+3*buf[l]+buf[m];
    g += (cnt[tt][p]==0);
  }
  return g;
}

/* hill climb a row */
static int build_row(int*buf,int r){
  for(int c=0;c<COLS;c++) buf[c]=rndint(3);
  int cur=score_of_buf(buf,r);
  int improved=1;
  while(improved){
    improved=0;
    for(int c=0;c<COLS;c++){
      int ov=buf[c]; int bd=0,bv=ov;
      for(int v=0;v<3;v++){ if(v==ov) continue;
        int d=gain(buf,c,v,r); if(d>bd){bd=d;bv=v;} }
      if(bd>0){ buf[c]=bv; cur+=bd; improved=1; }
    }
  }
  return cur;
}

int main(int argc,char**argv){
  unsigned long long seed=strtoull(argv[1],0,10);
  st=seed*2654435761ull+88172645463325252ull; if(!st) st=12345;
  const char*out=argv[2];
  int starts=atoi(argv[3]);   /* random starts per row */
  double tlim=atof(argv[4]);

  int t=0;
  for(int i=0;i<COLS;i++)for(int j=i+1;j<COLS;j++)for(int l=j+1;l<COLS;l++){
    tidx[i][j][l]=t; triples[t][0]=i; triples[t][1]=j; triples[t][2]=l; t++;
  }
  memset(cnt,0,sizeof cnt);
  int bestrow[COLS], buf[COLS];
  clock_t t0=clock();
  for(int r=0;r<ROWS;r++){
    int bg=-1;
    for(int s=0;s<starts;s++){
      int g=build_row(buf,r);
      if(g>bg){ bg=g; memcpy(bestrow,buf,sizeof buf); }
      if(((double)(clock()-t0))/CLOCKS_PER_SEC>tlim) break;
    }
    memcpy(M[r],bestrow,sizeof buf);
    for(int j=0;j<COLS;j++)for(int l=j+1;l<COLS;l++)for(int m=l+1;m<COLS;m++){
      int tt=tidx[j][l][m];
      cnt[tt][9*M[r][j]+3*M[r][l]+M[r][m]]++;
    }
    fprintf(stderr,"row %d gain %d\n",r,bg);
  }
  int sc=0;
  for(int tt=0;tt<NT;tt++)for(int p=0;p<27;p++) if(cnt[tt][p]) sc++;
  save(out);
  printf("SCORE %d\n",sc);
  return 0;
}
