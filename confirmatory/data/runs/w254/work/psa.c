#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <string.h>
#include <time.h>
#define MAXN 20
int n;
int A[MAXN][MAXN];
int posr[MAXN][MAXN], posc[MAXN][MAXN];
int cr[MAXN][MAXN], cc[MAXN][MAXN];
long pen; int sc;
int bestL[MAXN][MAXN]; int bestsc=-1;
static unsigned long long rs=88172645463325252ULL;
static inline unsigned long long rnd(){rs^=rs<<13;rs^=rs>>7;rs^=rs<<17;return rs;}
static inline int ri(int m){return (int)(rnd()%(unsigned long long)m);}
static inline double rd(){return (rnd()>>11)*(1.0/9007199254740992.0);}

void save(const char*p){FILE*f=fopen(p,"w");for(int i=0;i<n;i++){for(int c=0;c<n;c++)fprintf(f,c?" %d":"%d",A[i][c]);fprintf(f,"\n");}fclose(f);}
void load(const char*p){FILE*f=fopen(p,"r");if(!f){printf("nofile %s\n",p);exit(1);}for(int i=0;i<n;i++)for(int c=0;c<n;c++)if(fscanf(f,"%d",&A[i][c])!=1){printf("rd err\n");exit(1);}fclose(f);}

void rebuild(){
  for(int i=0;i<n;i++){for(int s=0;s<n;s++){posr[i][s]=-1;cr[i][s]=0;}}
  for(int c=0;c<n;c++){for(int s=0;s<n;s++){posc[c][s]=-1;cc[c][s]=0;}}
  pen=0;
  for(int i=0;i<n;i++)for(int c=0;c<n;c++){int v=A[i][c];
    if(posr[i][v]<0)posr[i][v]=c; cr[i][v]++;
    if(posc[c][v]<0)posc[c][v]=i; cc[c][v]++;}
  for(int i=0;i<n;i++)for(int s=0;s<n;s++){if(cr[i][s]>1)pen+=cr[i][s]-1;}
  for(int c=0;c<n;c++)for(int s=0;s<n;s++){if(cc[c][s]>1)pen+=cc[c][s]-1;}
  sc=0;
  for(int r1=0;r1<n;r1++)for(int r2=r1+1;r2<n;r2++)for(int c1=0;c1<n;c1++)for(int c2=c1+1;c2<n;c2++)
    if(A[r1][c1]==A[r2][c2]&&A[r1][c2]==A[r2][c1])sc++;
}
int inter_through(int r,int c,int val){
  int tot=0;
  for(int r2=0;r2<n;r2++){ if(r2==r)continue;
    int u=A[r2][c]; if(u==val)continue;
    int c2=posr[r][u]; if(c2<0||c2==c)continue;
    if(A[r2][c2]==val)tot++;
  }
  return tot;
}
/* set cell r,c to w; returns nothing, updates structures */
void setcell(int r,int c,int w){
  int v=A[r][c]; if(v==w)return;
  /* row counts */
  cr[r][v]--; if(cr[r][v]==0)posr[r][v]=-1; else if(posr[r][v]==c){int q=-1;for(int x=0;x<n;x++)if(A[r][x]==v){q=x;break;}posr[r][v]=q;}
  cr[r][w]++; if(posr[r][w]<0)posr[r][w]=c;
  cc[c][v]--; if(cc[c][v]==0)posc[c][v]=-1; else if(posc[c][v]==r){int q=-1;for(int x=0;x<n;x++)if(A[x][c]==v){q=x;break;}posc[c][v]=q;}
  cc[c][w]++; if(posc[c][w]<0)posc[c][w]=r;
  A[r][c]=w;
}
long pendelta(int r,int c,int v,int w){
  long d=0;
  int a=cr[r][v]-1,b=cr[r][w]+1; /* after */
  d+= (a>1?a-1:0)-(cr[r][v]>1?cr[r][v]-1:0);
  d+= (b>1?b-1:0)-(cr[r][w]>1?cr[r][w]-1:0);
  a=cc[c][v]-1;b=cc[c][w]+1;
  d+= (a>1?a-1:0)-(cc[c][v]>1?cc[c][v]-1:0);
  d+= (b>1?b-1:0)-(cc[c][w]>1?cc[c][w]-1:0);
  return d;
}
int islat(){return pen==0;}

int main(int argc,char**argv){
  n=atoi(argv[1]);
  const char*start=argc>2?argv[2]:0; const char*out=argc>3?argv[3]:"best.txt";
  long iters=argc>4?atol(argv[4]):10000000;
  double lam=argc>5?atof(argv[5]):10.0;
  double T0=argc>6?atof(argv[6]):1.2, T1=argc>7?atof(argv[7]):0.02;
  rs^=(unsigned long long)time(0)*1000003ULL + (unsigned long long)getpid();
  if(start)load(start); else for(int i=0;i<n;i++)for(int c=0;c<n;c++)A[i][c]=(i+c)%n;
  rebuild();
  printf("start sc=%d pen=%ld\n",sc,pen);
  if(pen==0){bestsc=sc;memcpy(bestL,A,sizeof A);save(out);}
  double F=(double)sc-lam*(double)pen;
  long acc=0;
  for(long it=0;it<iters;it++){
    double T=T0*pow(T1/T0,(double)it/(double)iters);
    int r=ri(n),c=ri(n); int v=A[r][c]; int w=ri(n-1); if(w>=v)w++;
    int dsc=inter_through(r,c,w)-inter_through(r,c,v);
    long dp=pendelta(r,c,v,w);
    double dF=(double)dsc-lam*(double)dp;
    if(dF>=0||rd()<exp(dF/T)){
      setcell(r,c,w); sc+=dsc; pen+=dp; F+=dF; acc++;
      if(pen==0&&sc>bestsc){bestsc=sc;memcpy(bestL,A,sizeof A);save(out);printf("it %ld best %d\n",it,bestsc);fflush(stdout);}
    }
  }
  printf("final best %d (acc %ld)\n",bestsc,acc);
  return 0;
}
