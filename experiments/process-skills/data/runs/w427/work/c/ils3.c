#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#define NX 7
#define NY 8
#define NZ 9
#define N (NX*NY*NZ)
int nbr[N][6];
int gx[N],gy[N],gz[N];
static inline int idx(int x,int y,int z){return (x*NY+y)*NZ+z;}
static unsigned long long s0=88172645463325252ULL;
static inline unsigned long long rnd(){s0^=s0<<13;s0^=s0>>7;s0^=s0<<17;return s0;}
static inline int rndi(int k){return (int)(rnd()%(unsigned long long)k);}
static inline double rndf(){return (double)(rnd()>>11)*(1.0/9007199254740992.0);}
int pos[N];
int path[N],save_[N];
int tabu[N];
int L;
int bestL; int best[N];
int chk(int*P,int n){
  static int pp[N];
  for(int i=0;i<n;i++)pp[P[i]]=i;
  for(int i=0;i<n;i++){
    int cnt=0;
    for(int k=0;k<6;k++){int w=nbr[P[i]][k]; int j=pp[w];
      // w in path? need membership test
    }
  }
  return 1;
}
// proper check
int validate(int*P,int n){
  int pp[N]; for(int i=0;i<N;i++)pp[i]=-1;
  for(int i=0;i<n;i++){ if(pp[P[i]]>=0) return 0; pp[P[i]]=i; }
  for(int i=0;i<n;i++){
    int cnt=0;
    for(int k=0;k<6;k++){int w=nbr[P[i]][k]; if(pp[w]>=0){ if(abs(pp[w]-i)!=1)return 0; cnt++; }}
    if(n==1){if(cnt!=0)return 0;}
    else if(i==0||i==n-1){if(cnt!=1)return 0;} else {if(cnt!=2)return 0;}
  }
  return 1;
}
void saveit(const char*fn,int*P,int n){
  FILE*f=fopen(fn,"w");
  for(int i=0;i<n;i++)fprintf(f,"%d %d %d\n",gx[P[i]],gy[P[i]],gz[P[i]]);
  fclose(f);
}
int noisePct=30;
// grow at both ends; returns
void grow(){
  while(1){
    int cand[12],sc[12],nc=0;
    for(int s=0;s<2;s++){
      int e = s?path[L-1]:path[0];
      for(int k=0;k<6;k++){int w=nbr[e][k];
        if(pos[w]>=0||tabu[w]>0)continue;
        int ok=1;
        for(int j=0;j<6;j++){int u=nbr[w][j]; if(u!=e&&pos[u]>=0){ok=0;break;}}
        if(!ok)continue;
        int free_=0;
        for(int j=0;j<6;j++){int u=nbr[w][j]; if(u!=e&&pos[u]<0&&tabu[u]==0)free_++;}
        cand[nc]=w;sc[nc]=free_*2+s;nc++;
      }
    }
    if(nc==0)break;
    int pick;
    if(rndi(100)<noisePct)pick=rndi(nc);
    else{int bs=1<<30;pick=0;for(int i=0;i<nc;i++)if(sc[i]<bs){bs=sc[i];pick=i;}}
    int v=cand[pick];
    // determine end
    int is0=0,is1=0;
    for(int k=0;k<6;k++){if(nbr[v][k]==path[0])is0=1; if(nbr[v][k]==path[L-1])is1=1;}
    if(is1&&(L>1||!is0)){ pos[v]=L; path[L++]=v; }
    else if(is0){ for(int i=L;i>0;i--){path[i]=path[i-1];pos[path[i]]=i;} path[0]=v;pos[v]=0;L++; }
    else { pos[v]=L; path[L++]=v; }
  }
}
int main(int argc,char**argv){
  for(int x=0;x<NX;x++)for(int y=0;y<NY;y++)for(int z=0;z<NZ;z++){
    int v=idx(x,y,z);gx[v]=x;gy[v]=y;gz[v]=z;
    nbr[v][0]=idx((x+1)%NX,y,z);nbr[v][1]=idx((x+NX-1)%NX,y,z);
    nbr[v][2]=idx(x,(y+1)%NY,z);nbr[v][3]=idx(x,(y+NY-1)%NY,z);
    nbr[v][4]=idx(x,y,(z+1)%NZ);nbr[v][5]=idx(x,y,(z+NZ-1)%NZ);
  }
  long iters=argc>1?atol(argv[1]):2000000;
  int maxcut=argc>2?atoi(argv[2]):10;
  int tabut=argc>3?atoi(argv[3]):3;
  noisePct=argc>4?atoi(argv[4]):30;
  if(argc>5)s0=(unsigned long long)atoll(argv[5])*2654435761ULL+7;
  memset(pos,-1,sizeof(pos));memset(tabu,0,sizeof(tabu));
  // init: random start, greedy
  L=0; int st=rndi(N); path[L++]=st; pos[st]=0; grow();
  bestL=L; memcpy(best,path,sizeof(int)*L);
  if(!validate(best,bestL)){printf("INIT INVALID\n");return 1;}
  saveit("/work/c/ils3_best.txt",best,bestL);
  long lastImp=0;
  int tmp[N];
  for(long it=0;it<iters;it++){
    memcpy(tmp,path,sizeof(int)*L); int L0=L;
    int cut;
    if(rndi(100)<80){int k=1+rndi(maxcut);cut=L-1-k;if(cut<0)cut=0;}
    else cut=rndi(L);
    for(int i=cut+1;i<L;i++){pos[path[i]]=-1;tabu[path[i]]=1+rndi(tabut);}
    L=cut+1;
    grow();
    for(int i=0;i<N;i++)if(tabu[i]>0)tabu[i]--;
    int ok=L>=L0;
    if(ok){
      if(L>bestL){
        if(validate(path,L)){bestL=L;memcpy(best,path,sizeof(int)*L);saveit("/work/c/ils3_best.txt",best,bestL);lastImp=it;}
        else {printf("BUG invalid path at it %ld\n",it);return 1;}
      }
    } else {
      for(int i=0;i<L;i++)pos[path[i]]=-1;
      L=L0;memcpy(path,tmp,sizeof(int)*L0);for(int i=0;i<L;i++)pos[path[i]]=i;
    }
    if(it-lastImp>20000){
      // kick: restart from best with large cut
      for(int i=0;i<L;i++)pos[path[i]]=-1;
      L=bestL;memcpy(path,best,sizeof(int)*bestL);for(int i=0;i<L;i++)pos[path[i]]=i;
      int c2=bestL/2+rndi(bestL/2+1);
      for(int i=c2;i<L;i++){pos[path[i]]=-1;tabu[path[i]]=1+rndi(4);}
      L=c2;grow();
      if(L>bestL&&validate(path,L)){bestL=L;memcpy(best,path,sizeof(int)*L);saveit("/work/c/ils3_best.txt",best,bestL);}
      lastImp=it;
    }
  }
  printf("ILS3 best %d\n",bestL);
  return 0;
}
