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
static int pc(int r1,int r2){int p[32],i;for(i=0;i<n;i++)p[L[r1][i]]=L[r2][i];int cnt=0;for(i=0;i<n;i++){int y=p[i];if(y>i&&p[y]==i)cnt++;}return cnt;}
static int total(void){int t=0,r,s;for(r=0;r<n;r++)for(s=r+1;s<n;s++)t+=pc(r,s);return t;}
int main(int argc,char**argv){
  n=atoi(argv[1]); int iters=atoi(argv[2]); rs=strtoull(argv[3],0,10);
  double T0=atof(argv[4]), T1=atof(argv[5]); int mode=atoi(argv[6]);
  int r,s,i;
  /* init: dihedral-like */
  int m=n/2;
  if(mode==0){ /* dihedral of order n (n even) : (i,b) */
    for(r=0;r<n;r++)for(s=0;s<n;s++){int ii=r/2,b=r%2,jj=s/2,cc=s%2;int k=((ii+(cc?-jj:jj))%m+m)%m;L[r][s]=k*2+((b+cc)%2);}
  } else { /* cyclic */
    for(r=0;r<n;r++)for(s=0;s<n;s++)L[r][s]=(r+s)%n;
  }
  for(r=0;r<n;r++)for(s=r+1;s<n;s++){int v=pc(r,s);c[r][s]=c[s][r]=v;}
  int cur=total(); int bst=cur; memcpy(best,L,sizeof(L));
  fprintf(stderr,"start %d\n",cur);
  int it, pos[32], x[32], p[32];
  for(it=0;it<iters;it++){
    double T=T0*pow(T1/T0,(double)it/iters);
    int r1=rnd()%n,r2=rnd()%n; if(r1==r2)continue;
    int trans = (rnd()&1);
    /* build permutation p */
    int q,k;
    if(!trans){
      for(i=0;i<n;i++)p[L[r1][i]]=L[r2][i];
      for(i=0;i<n;i++)pos[L[r1][i]]=i;
    } else {
      for(i=0;i<n;i++)p[L[i][r1]]=L[i][r2];
      for(i=0;i<n;i++)pos[L[i][r1]]=i;
    }
    /* pick random cycle of length>=3 */
    int start=rnd()%n; int len=0; int cur2=start;
    do{ x[len++]=cur2; cur2=p[cur2]; }while(cur2!=start && len<n);
    if(len<3) continue;
    int cnt2=0;
    for(i=0;i<len;i++) if(p[x[i]]==x[(i+1)%len] && (i+1)%len==i) cnt2++;
    /* only cycles len>=3 chosen */
    if(len>n) continue;
    int old=0;
    if(!trans){ for(s=0;s<n;s++) if(s!=r1&&s!=r2) old+=c[r1][s]+c[r2][s]; old+=c[r1][r2]; }
    else { for(s=0;s<n;s++) if(s!=r1&&s!=r2) old+=c[r1][s]+c[r2][s]; old+=c[r1][r2]; }
    for(k=0;k<len;k++){ int col=pos[x[k]]; int tmp=L[r1][col];L[r1][col]=L[r2][col];L[r2][col]=tmp; }
    int nw=0;
    if(!trans){
      for(s=0;s<n;s++) if(s!=r1&&s!=r2){int v=pc(r1,s);c[r1][s]=c[s][r1]=v;nw+=v;v=pc(r2,s);c[r2][s]=c[s][r2]=v;nw+=v;}
      {int v=pc(r1,r2);c[r1][r2]=c[r2][r1]=v;nw+=v;}
    } else {
      for(s=0;s<n;s++) if(s!=r1&&s!=r2){int v=pc(s,r1);c[s][r1]=c[r1][s]=v;nw+=v;v=pc(s,r2);c[s][r2]=c[r2][s]=v;nw+=v;}
      {int v=pc(r1,r2);c[r1][r2]=c[r2][r1]=v;nw+=v;}
    }
    int d=nw-old;
    {int tv=total(); if(tv!=cur+d){printf("MISMATCH it=%d cur=%d d=%d total=%d r1=%d r2=%d trans=%d len=%d\n",it,cur,d,tv,r1,r2,trans,len); for(i=0;i<len;i++)printf("x%d=%d ",i,x[i]); printf("\n"); return 1;}}
    if(d>=0||rndd()<exp(d/T)){ cur+=d; if(cur>bst){bst=cur;memcpy(best,L,sizeof(L));} }
    else { for(k=0;k<len;k++){ int col=pos[x[k]]; int tmp=L[r1][col];L[r1][col]=L[r2][col];L[r2][col]=tmp; }
           if(!trans){ for(s=0;s<n;s++) if(s!=r1&&s!=r2){int v=pc(r1,s);c[r1][s]=c[s][r1]=v;v=pc(r2,s);c[r2][s]=c[s][r2]=v;}
             {int v=pc(r1,r2);c[r1][r2]=c[r2][r1]=v;} }
           else { for(s=0;s<n;s++) if(s!=r1&&s!=r2){int v=pc(s,r1);c[s][r1]=c[r1][s]=v;v=pc(s,r2);c[s][r2]=c[r2][s]=v;}
             {int v=pc(r1,r2);c[r1][r2]=c[r2][r1]=v;} }
    }
  }
  printf("%d\n",bst);
  for(r=0;r<n;r++){for(s=0;s<n;s++)printf("%d ",best[r][s]);printf("\n");}
  return 0;
}
