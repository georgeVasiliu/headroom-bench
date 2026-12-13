#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

static int D0=7,D1=8,D2=9,NV=504;
static int nbr[504][6];
static unsigned char used[504], cnt[504];
static int P[600], m;
static int gi,gj,mode;
static int addA[600],na,addB[600],nb;
static int foundBest, foundPath[600];
static long long nodes, nodeLimit;
static clock_t t0; static double tlimit;
static unsigned long long rs=88172645463325252ULL;
static inline unsigned rnd(void){rs^=rs<<13;rs^=rs>>7;rs^=rs<<17;return (unsigned)(rs>>32);}
static int adj(int a,int b){for(int i=0;i<6;i++)if(nbr[a][i]==b)return 1;return 0;}

static void save(void){
  FILE*f=fopen("/work/best.txt","w");
  for(int i=0;i<foundBest;i++){int v=foundPath[i];fprintf(f,"%d %d %d\n",v/(D1*D2),(v/D2)%D1,v%D2);}
  fclose(f);
}
static void greedyExt(int*out,int L){
  /* recompute used/cnt for out, then extend both ends greedily */
  static unsigned char u2[504],c2[504];
  memset(u2,0,NV);memset(c2,0,NV);
  for(int i=0;i<L;i++)u2[out[i]]=1;
  for(int i=0;i<L;i++)for(int k=0;k<6;k++)c2[nbr[out[i]][k]]++;
  for(;;){
    int grew=0;
    for(int side=0;side<2;side++){
      int e=side?out[L-1]:out[0];
      int c[6],n=0;
      for(int k=0;k<6;k++){int u=nbr[e][k];if(!u2[u]&&c2[u]==1)c[n++]=u;}
      if(!n)continue;
      int bc=99,bi=0;
      for(int i=0;i<n;i++){int x=c[i],o=0;for(int k=0;k<6;k++){int w=nbr[x][k];if(!u2[w]&&c2[w]==0)o++;}if(o<bc){bc=o;bi=i;}}
      int u=c[bi];
      if(side==0){memmove(out+1,out,4*L);out[0]=u;}else out[L]=u;
      u2[u]=1;for(int k=0;k<6;k++)c2[nbr[u][k]]++;L++;grew=1;
      break;
    }
    if(!grew)return;
  }
}
static void record(int junc){
  int tmp[600];int L=0;
  if(mode==0){
    for(int t=0;t<gi;t++)tmp[L++]=P[t];
    for(int t=0;t<na;t++)tmp[L++]=addA[t];
    if(junc>=0)tmp[L++]=junc;
    for(int t=nb-1;t>=0;t--)tmp[L++]=addB[t];
    for(int t=gj+1;t<m;t++)tmp[L++]=P[t];
  } else {
    for(int t=na-1;t>=0;t--)tmp[L++]=addA[t];
    for(int t=gj+1;t<m;t++)tmp[L++]=P[t];
    for(int t=0;t<nb;t++)tmp[L++]=addB[t];
  }
  if(L>foundBest+8){greedyExt(tmp,L);L=0;while(L<600&&0);}
  /* greedyExt modified length; recompute */
  /* greedyExt returns nothing: recompute length by scanning? use static */
  return;
}
/* simpler: record via explicit length handling */
static void record2(int junc,int L){
  int tmp[600];int q=0;
  if(mode==0){
    for(int t=0;t<gi;t++)tmp[q++]=P[t];
    for(int t=0;t<na;t++)tmp[q++]=addA[t];
    if(junc>=0)tmp[q++]=junc;
    for(int t=nb-1;t>=0;t--)tmp[q++]=addB[t];
    for(int t=gj+1;t<m;t++)tmp[q++]=P[t];
  } else {
    for(int t=na-1;t>=0;t--)tmp[q++]=addA[t];
    for(int t=gj+1;t<m;t++)tmp[q++]=P[t];
    for(int t=0;t<nb;t++)tmp[q++]=addB[t];
  }
  if(q>foundBest){foundBest=q;memcpy(foundPath,tmp,4*q);}
}
static void dfs(int f1,int f2,int len){
  if(++nodes>nodeLimit)return;
  if((nodes&4095)==0&&(double)(clock()-t0)/CLOCKS_PER_SEC>tlimit)return;
  if(mode==0){
    if(adj(f1,f2))record2(-1,len);
    else{
      for(int k=0;k<6;k++){int u=nbr[f1][k];if(!used[u]&&cnt[u]==2&&adj(u,f2)){record2(u,len+1);}}
    }
  } else {
    if(len>foundBest){foundBest=len;
      int q=0;int tmp[600];
      for(int t=na-1;t>=0;t--)tmp[q++]=addA[t];
      for(int t=gj+1;t<m;t++)tmp[q++]=P[t];
      for(int t=0;t<nb;t++)tmp[q++]=addB[t];
      memcpy(foundPath,tmp,4*q);
    }
  }
  int c1[6],n1=0,c2[6],n2=0;
  for(int k=0;k<6;k++){int u=nbr[f1][k];if(!used[u]&&cnt[u]==1)c1[n1++]=u;}
  for(int k=0;k<6;k++){int u=nbr[f2][k];if(!used[u]&&cnt[u]==1)c2[n2++]=u;}
  if(!n1&&!n2)return;
  int side;
  if(!n1)side=1;else if(!n2)side=0;else if(n1<n2)side=0;else if(n2<n1)side=1;else side=(int)(rnd()&1);
  int*cs=side?c2:c1;int nc=side?n2:n1;
  int ord[6],key[6];
  for(int i=0;i<nc;i++){int x=cs[i],o=0;for(int k=0;k<6;k++){int w=nbr[x][k];if(!used[w]&&cnt[w]==0)o++;}key[i]=o;ord[i]=i;}
  for(int i=1;i<nc;i++){int kk=ord[i],j=i-1;while(j>=0&&key[ord[j]]>key[kk]){ord[j+1]=ord[j];j--;}ord[j+1]=kk;}
  for(int i=0;i<nc;i++){
    int u=cs[ord[i]];
    used[u]=1;
    for(int k=0;k<6;k++)cnt[nbr[u][k]]++;
    cnt[u]=1+0;
    int saved=0;
    if(side==0){addA[na++]=u;saved=na-1;}else{addB[nb++]=u;saved=nb-1;}
    if(side==0)dfs(u,f2,len+1);else dfs(f1,u,len+1);
    if(side==0)na--;else nb--;
    for(int k=0;k<6;k++)cnt[nbr[u][k]]--;
    used[u]=0;
    if(nodes>nodeLimit)return;
    if((nodes&4095)==0&&(double)(clock()-t0)/CLOCKS_PER_SEC>tlimit)return;
  }
}
int main(int argc,char**argv){
  double tl=argc>1?atof(argv[1]):30.0;
  nodeLimit=argc>2?atoll(argv[2]):300000;
  if(argc>3)rs=strtoull(argv[3],0,10)*2654435761ULL+12345;
  int DD[3]={D0,D1,D2};
  for(int x=0;x<D0;x++)for(int y=0;y<D1;y++)for(int z=0;z<D2;z++){
    int v=(x*D1+y)*D2+z;int k=0;
    for(int d=0;d<3;d++)for(int s=-1;s<=1;s+=2){
      int w[3]={x,y,z};w[d]=(w[d]+s+DD[d])%DD[d];
      nbr[v][k++]=(w[0]*D1+w[1])*D2+w[2];
    }
  }
  FILE*f=fopen("/work/best.txt","r");
  m=0;int a,b,c;
  while(fscanf(f,"%d %d %d",&a,&b,&c)==3){P[m++]=(a*D1+b)*D2+c;}
  fclose(f);
  foundBest=m;memcpy(foundPath,P,4*m);
  fprintf(stderr,"start m=%d\n",m);
  t0=clock();
  long it=0;
  while((double)(clock()-t0)/CLOCKS_PER_SEC<tl){
    it++;
    /* choose window */
    int r=rnd()%100;
    memset(used,0,NV);memset(cnt,0,NV);
    if(r<75){ /* middle window */
      mode=0;
      gi=1+(int)(rnd()%(m-2>0?m-2:1));
      int maxk=60;int k=2+(int)(rnd()%maxk);
      gj=gi+k-1; if(gj>m-2)gj=m-2;
      for(int t=0;t<gi;t++)used[P[t]]=1;
      for(int t=gj+1;t<m;t++)used[P[t]]=1;
    } else { /* prefix removal */
      mode=1;
      gi=0;gj=(int)(rnd()%m);
      for(int t=gj+1;t<m;t++)used[P[t]]=1;
    }
    if(mode==0&&gj<=gi){continue;}
    for(int t=0;t<NV;t++)if(used[t])for(int k2=0;k2<6;k2++)cnt[nbr[t][k2]]++;
    na=nb=0;nodes=0;
    if(mode==0){
      dfs(P[gi-1],P[gj+1],gi+(m-1-gj));
    } else {
      if(gj+1>=m)continue;
      dfs(P[gj+1],P[m-1],m-1-gj);
    }
    if(foundBest>m){m=foundBest;memcpy(P,foundPath,4*m);save();fprintf(stderr,"it=%ld new m=%d\n",it,m);}
  }
  fprintf(stderr,"done it=%ld best=%d\n",it,foundBest);
  return 0;
}
