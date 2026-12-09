#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <string.h>
int k,m;
int Q[4][12][12];
unsigned long long rs;
static inline unsigned long long rnd(){rs^=rs<<13;rs^=rs>>7;rs^=rs<<17;return rs;}
static inline int ir(int x){return (int)(rnd()%(unsigned long long)x);}
static double ur(){return (rnd()>>11)*(1.0/9007199254740992.0);}
// perms
void comp(int*out,int*a,int*b){for(int i=0;i<m;i++)out[i]=a[b[i]];}
int inv_[12];
void invp(int*out,int*a){for(int i=0;i<m;i++)out[a[i]]=i;}
int n2(int*p){int c=0;for(int i=0;i<m;i++){int t=p[i];if(t!=i&&p[t]==i&&i<t)c++;}return c;}
int fx(int*p){int c=0;for(int i=0;i<m;i++)if(p[i]==i)c++;return c;}
int g(int*p){ // #fix + 2*#2cyc
  return fx(p)+2*n2(p);
}
// sigma for pair of blocks a,a2 and rows i,i2 : (row i2 of Q[a2]) o (row i of Q[a])^{-1}
int sigma(int a,int a2,int i,int i2,int*out){
  int iv[12];invp(iv,Q[a][i]);int tmp[12];comp(tmp,Q[a2][i2],iv);memcpy(out,tmp,sizeof(int)*m);return 0;
}
long eval(){
  long tot=0;
  for(int a=0;a<k;a++){
    for(int i=0;i<m;i++)for(int j=i+1;j<m;j++){
      int iv[12];invp(iv,Q[a][i]);int t[12];comp(t,Q[a][j],iv);tot+=(long)k*n2(t);
    }
  }
  for(int a=0;a<k;a++)for(int b=a+1;b<k;b++)for(int i=0;i<m;i++)for(int j=0;j<m;j++){
    int t[12];sigma(a,b,i,j,t);tot+=(long)(k/2)*g(t);
  }
  return tot;
}
int main(int argc,char**argv){
  k=atoi(argv[1]);m=atoi(argv[2]);rs=strtoull(argv[3],0,10);
  double T0=atof(argv[4]),T1=atof(argv[5]);long iters=atol(argv[6]);
  for(int a=0;a<k;a++)for(int i=0;i<m;i++)for(int j=0;j<m;j++)Q[a][i][j]=(i+j)%m;
  long cur=eval(),best=cur;int bQ[4][12][12];memcpy(bQ,Q,sizeof(Q));
  for(long it=0;it<iters;it++){
    double T=T0*pow(T1/T0,(double)it/(double)iters);
    int a=ir(k);
    int bak[12][12];memcpy(bak,Q[a],sizeof(bak));
    // 2-row or 2-column trade inside Q[a]
    int r1=ir(m),r2=ir(m); if(r1==r2) continue;
    int cols[12],ncol=0;int perm[12],colof[12];
    if(ir(2)==0){
      for(int c=0;c<m;c++){perm[Q[a][r1][c]]=Q[a][r2][c];colof[Q[a][r1][c]]=c;}
      int seen[12];memset(seen,0,sizeof(seen));int st[12],ln[12],nc=0;
      for(int s=0;s<m;s++)if(!seen[s]){int x=s,l=0;while(!seen[x]){seen[x]=1;x=perm[x];l++;}st[nc]=s;ln[nc]=l;nc++;}
      int p=ir(nc); if(ln[p]<2)continue; int x=st[p];
      do{cols[ncol++]=colof[x];x=perm[x];}while(x!=st[p]);
      for(int i=0;i<ncol;i++){int c=cols[i];int t=Q[a][r1][c];Q[a][r1][c]=Q[a][r2][c];Q[a][r2][c]=t;}
    } else {
      int c1=r1,c2=r2;int rowof[12];
      for(int r=0;r<m;r++){perm[Q[a][r][c1]]=Q[a][r][c2];rowof[Q[a][r][c1]]=r;}
      int seen[12];memset(seen,0,sizeof(seen));int st[12],ln[12],nc=0;
      for(int s=0;s<m;s++)if(!seen[s]){int x=s,l=0;while(!seen[x]){seen[x]=1;x=perm[x];l++;}st[nc]=s;ln[nc]=l;nc++;}
      int p=ir(nc); if(ln[p]<2)continue; int x=st[p];
      do{cols[ncol++]=rowof[x];x=perm[x];}while(x!=st[p]);
      for(int i=0;i<ncol;i++){int r=cols[i];int t=Q[a][r][c1];Q[a][r][c1]=Q[a][r][c2];Q[a][r][c2]=t;}
    }
    long nv=eval();long d=nv-cur;
    if(d>=0||ur()<exp((double)d/T)){cur=nv;if(cur>best){best=cur;memcpy(bQ,Q,sizeof(Q));}}
    else{memcpy(Q[a],bak,sizeof(bak));}
    if(0){}
  }
  printf("k=%d m=%d best=%ld\n",k,m,best);
  // build order20 square from bQ
  int N=k*m;static int L[20][20];
  for(int a=0;a<k;a++)for(int i=0;i<m;i++)for(int b=0;b<k;b++)for(int j=0;j<m;j++){
    L[a*m+i][b*m+j]=((a^b)*m)+bQ[a][i][j];
  }
  char fn[80];sprintf(fn,"fam_%d_%d_%ld.txt",k,m,best);
  FILE*f=fopen(fn,"w");
  for(int r=0;r<N;r++){for(int c=0;c<N;c++)fprintf(f,"%d%c",L[r][c],c==N-1?'\n':' ');}
  fclose(f);
  return 0;
}
