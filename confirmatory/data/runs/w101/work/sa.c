#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
static int n;
static int L[32][32], best[32][32];
static int c[32][32];
static unsigned long long rs=88172645463325252ULL;
static inline unsigned rnd(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return (unsigned)(rs>>33); }
static inline double rndd(void){ return (rnd()%1000000)/1000000.0; }
static int pc(int r1,int r2){
  int p[32]; int i;
  for(i=0;i<n;i++) p[L[r1][i]]=L[r2][i];
  int cnt=0;
  for(i=0;i<n;i++){int y=p[i]; if(y>i&&p[y]==i)cnt++;}
  return cnt;
}
static int total(void){int t=0,r,s;for(r=0;r<n;r++)for(s=r+1;s<n;s++)t+=pc(r,s);return t;}
static void recompute(void){int r,s;for(r=0;r<n;r++)for(s=r+1;s<n;s++){int v=pc(r,s);c[r][s]=v;c[s][r]=v;}}
int main(int argc,char**argv){
  n=atoi(argv[1]); int iters=atoi(argv[2]); rs=strtoull(argv[3],0,10);
  double T0=atof(argv[4]), T1=atof(argv[5]); int kmax=atoi(argv[6]); int mode=atoi(argv[7]);
  int r,s,i,j;
  if(mode==0){ /* cyclic */
    for(r=0;r<n;r++)for(s=0;s<n;s++)L[r][s]=(r+s)%n;
  } else if(mode==1){ /* dihedral-ish: element (i,bit) */
    /* rows/cols indexed by (i,b): i in Z_{n/2}, b in Z_2 ; L[(i,b)][(j,c)] = (i + (c? -j:j), b+c) */
    int m=n/2;
    for(r=0;r<n;r++)for(s=0;s<n;s++){
      int i=r/2,b=r%2,jj=s/2,cc=s%2;
      int ii=((i+(cc? -jj: jj))%m+m)%m;
      L[r][s]=ii*2+((b+cc)%2);
    }
  } else { /* random: cyclic then random trades */
    for(r=0;r<n;r++)for(s=0;s<n;s++)L[r][s]=(r+s)%n;
    int t; for(t=0;t<20000;t++){
      int r1=rnd()%n,r2=rnd()%n; if(r1==r2)continue;
      int k=1+rnd()%kmax; int q;
      for(q=0;q<k;q++){int col=rnd()%n; int tmp=L[r1][col];L[r1][col]=L[r2][col];L[r2][col]=tmp;}
    }
  }
  recompute(); int cur=total(); int bst=cur; memcpy(best,L,sizeof(L));
  fprintf(stderr,"start %d\n",cur);
  int it;
  for(it=0;it<iters;it++){
    double T=T0*pow(T1/T0,(double)it/iters);
    int r1=rnd()%n,r2=rnd()%n; if(r1==r2)continue;
    int k=1+rnd()%kmax;
    int cols[32]; int q,used[32]; memset(used,0,sizeof(used));
    for(q=0;q<k;q++){int col; do{col=rnd()%n;}while(used[col]); used[col]=1; cols[q]=col;}
    int old=0;
    for(s=0;s<n;s++) if(s!=r1&&s!=r2) old+=c[r1][s]+c[r2][s];
    old+=c[r1][r2];
    for(q=0;q<k;q++){int col=cols[q]; int tmp=L[r1][col];L[r1][col]=L[r2][col];L[r2][col]=tmp;}
    int nw=0;
    for(s=0;s<n;s++) if(s!=r1&&s!=r2){int v=pc(r1,s);c[r1][s]=c[s][r1]=v;nw+=v;v=pc(r2,s);c[r2][s]=c[s][r2]=v;nw+=v;}
    {int v=pc(r1,r2);c[r1][r2]=c[r2][r1]=v;nw+=v;}
    int d=nw-old;
    if(d>=0||rndd()<exp(d/T)){ cur+=d; if(cur>bst){bst=cur;memcpy(best,L,sizeof(L));} }
    else { for(q=0;q<k;q++){int col=cols[q]; int tmp=L[r1][col];L[r1][col]=L[r2][col];L[r2][col]=tmp;}
           /* restore c */ for(s=0;s<n;s++) if(s!=r1&&s!=r2){int v=pc(r1,s);c[r1][s]=c[s][r1]=v;v=pc(r2,s);c[r2][s]=c[s][r2]=v;}
           {int v=pc(r1,r2);c[r1][r2]=c[r2][r1]=v;}
    }
  }
  printf("%d\n",bst);
  for(r=0;r<n;r++){for(s=0;s<n;s++)printf("%d ",best[r][s]);printf("\n");}
  return 0;
}
