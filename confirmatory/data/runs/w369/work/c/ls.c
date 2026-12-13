#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>
#define N 20
static int L[N][N], pos[N][N], cnt[N][N];
static unsigned rs=12345;
static inline unsigned rnd(){ rs^=rs<<13; rs^=rs>>17; rs^=rs<<5; return rs; }

static int paircount(int a,int b){
  int f[N],s,c=0;
  for(s=0;s<N;s++) f[s]=L[b][pos[a][s]];
  for(s=0;s<N;s++) if(f[s]!=s && f[f[s]]==s) c++;
  return c>>1;
}
static int total(void){int t=0,a,b;for(a=0;a<N;a++)for(b=a+1;b<N;b++)t+=cnt[a][b];return t;}
static void recompute_all(void){int a,b;for(a=0;a<N;a++)for(b=a+1;b<N;b++)cnt[a][b]=paircount(a,b);}

static void build_dihedral(void){
  /* D_20: elements (a,b) a in Z2, b in Z10 ; (a,b)*(c,d) = (a+c, (-1)^a d + b) */
  int a,b,c,d;
  for(a=0;a<2;a++)for(b=0;b<10;b++)for(c=0;c<2;c++)for(d=0;d<10;d++){
    int e1=(a+c)&1;
    int e2=((a? -d : d)+b)%10; if(e2<0)e2+=10;
    L[a*10+b][c*10+d]=e1*10+e2;
  }
}
static void build_cyclic(int mul,int add){ /* L[r][c]=(mul*r+c)%N */
  int r,c; for(r=0;r<N;r++)for(c=0;c<N;c++) L[r][c]=((mul*r+c+add)%N+N)%N;
}
static void fixpos(void){int r,c;for(r=0;r<N;r++)for(c=0;c<N;c++)pos[r][L[r][c]]=c;}
static int check(void){int r,c,s; for(r=0;r<N;r++){int seen[N]={0};for(c=0;c<N;c++){if(seen[L[r][c]])return 0;seen[L[r][c]]=1;}}
  for(c=0;c<N;c++){int seen[N]={0};for(r=0;r<N;r++){if(seen[L[r][c]])return 0;seen[L[r][c]]=1;}} return 1;}
static void save(const char*path,int val){
  FILE*f=fopen(path,"w");int r,c;for(r=0;r<N;r++){for(c=0;c<N;c++)fprintf(f,c?" %d":"%d",L[r][c]);fprintf(f,"\n");}fclose(f);
  printf("saved %d\n",val); fflush(stdout);
}
static int best=0;
static void trysave(int val,const char*path){ if(val>best){best=val; save(path,val);} }

int main(int argc,char**argv){
  double T0=atof(argv[1]), T1=atof(argv[2]);
  long moves=atol(argv[3]); int seed=atoi(argv[4]); const char*out=argv[5];
  rs=seed*2654435761u+1;
  build_dihedral(); fixpos(); recompute_all();
  int cur=total();
  printf("start %d\n",cur); trysave(cur,out);
  long m; double T;
  int aff[64],naff;
  for(m=0;m<moves;m++){
    T=T0*pow(T1/T0,(double)m/(double)moves);
    int r1=rnd()%N, r2=rnd()%N;
    if(r1==r2) continue;
    if(r1>r2){int t=r1;r1=r2;r2=t;}
    int c1=rnd()%N, c2=rnd()%N;
    if(c1==c2) continue;
    /* affected pairs */
    naff=0;
    int x; for(x=0;x<N;x++){ if(x!=r1) aff[naff++]=(x<r1? x*N+r1 : r1*N+x); }
    for(x=0;x<N;x++){ if(x!=r2) aff[naff++]=(x<r2? x*N+r2 : r2*N+x); }
    /* dedupe not needed: cnt[r1][r2] appears twice? r1 appears in second loop if x=r1 -> pair r1,r2 ; and r2 appears in first loop -> pair r2,r1 same. So duplicates. */
    int oldsum=0,i;
    /* compute unique affected list */
    int uaff[64],nu=0;
    for(i=0;i<naff;i++){int j,dup=0;for(j=0;j<nu;j++)if(uaff[j]==aff[i]){dup=1;break;} if(!dup)uaff[nu++]=aff[i];}
    for(i=0;i<nu;i++) oldsum+=cnt[uaff[i]/N][uaff[i]%N];
    /* apply swap */
    int t1=L[r1][c1],t2=L[r1][c2],t3=L[r2][c1],t4=L[r2][c2];
    L[r1][c1]=t2; L[r1][c2]=t1; L[r2][c1]=t4; L[r2][c2]=t3;
    pos[r1][t2]=c1; pos[r1][t1]=c2; pos[r2][t4]=c1; pos[r2][t3]=c2;
    int newsum=0;
    for(i=0;i<nu;i++){int a=uaff[i]/N,b=uaff[i]%N; cnt[a][b]=paircount(a,b); newsum+=cnt[a][b];}
    int delta=newsum-oldsum;
    int acc=0;
    if(delta>=0) acc=1;
    else { double p=exp((double)delta/T); if((double)(rnd()%1000000)/1000000.0<p) acc=1; }
    if(acc){ cur+=delta; trysave(cur,out); }
    else { /* undo */
      L[r1][c1]=t1; L[r1][c2]=t2; L[r2][c1]=t3; L[r2][c2]=t4;
      pos[r1][t1]=c1; pos[r1][t2]=c2; pos[r2][t3]=c1; pos[r2][t4]=c2;
      for(i=0;i<nu;i++){int a=uaff[i]/N,b=uaff[i]%N; cnt[a][b]=paircount(a,b);}
    }
  }
  printf("end cur=%d best=%d check=%d\n",cur,best,check());
  return 0;
}
