#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#define NX 7
#define NY 8
#define NZ 9
#define N 504
static int nb[N][6],in[N],deg[N],cnt2[N],size_;
static int bestS[N],bestL;
static unsigned long long rs=88172645463325252ULL;
static inline unsigned rnd(void){rs^=rs<<13;rs^=rs>>7;rs^=rs<<17;return (unsigned)(rs>>11);}
static inline int idx(int x,int y,int z){return (x*NY+y)*NZ+z;}
static void build(void){int x,y,z;for(x=0;x<NX;x++)for(y=0;y<NY;y++)for(z=0;z<NZ;z++){int v=idx(x,y,z),m=0;
nb[v][m++]=idx((x+1)%NX,y,z);nb[v][m++]=idx((x+NX-1)%NX,y,z);nb[v][m++]=idx(x,(y+1)%NY,z);
nb[v][m++]=idx(x,(y+NY-1)%NY,z);nb[v][m++]=idx(x,y,(z+1)%NZ);nb[v][m++]=idx(x,y,(z+NZ-1)%NZ);}}
static inline void doAdd(int v){int k,j;in[v]=1;size_++;for(k=0;k<6;k++){int u=nb[v][k];deg[u]++;if(in[u]&&deg[u]==2)for(j=0;j<6;j++)cnt2[nb[u][j]]++;}}
static inline void doRem(int v){int k,j;in[v]=0;size_--;for(k=0;k<6;k++){int u=nb[v][k];deg[u]--;if(in[u]&&deg[u]==1)for(j=0;j<6;j++)cnt2[nb[u][j]]--;}}
static inline int feas(int v){return (!in[v])&&deg[v]<=2&&cnt2[v]==0;}
/* largest component of S; returns size, fills comp[] with its vertices */
static int largest(int*S,int*comp){static int seen[N],st[N];int bi=-1,bs=0,cc[N];
 memset(seen,0,sizeof(seen));
 for(int v=0;v<N;v++)if(S[v]&&!seen[v]){int sp=0,c=0;st[sp++]=v;seen[v]=1;while(sp){int u=st[--sp];cc[c++]=u;for(int k=0;k<6;k++){int w=nb[u][k];if(S[w]&&!seen[w]){seen[w]=1;st[sp++]=w;}}}
   if(c>bs){bs=c;for(int i=0;i<c;i++)comp[i]=cc[i];}}
 return bs;}
int main(int argc,char**argv){
 double tl=argc>1?atof(argv[1]):10.0; rs^=(unsigned long long)(atoll(argv[2])*2654435761u+7u);
 build();bestL=0;clock_t t0=clock();int comp[N];
 while((double)(clock()-t0)/CLOCKS_PER_SEC<tl){
  memset(in,0,sizeof(in));memset(deg,0,sizeof(deg));memset(cnt2,0,sizeof(cnt2));size_=0;
  int stall=0;
  while(stall<4000){
   if((double)(clock()-t0)/CLOCKS_PER_SEC>tl)break;
   double r=(rnd()&0xFFFFFF)/16777216.0;
   if(r<0.6){int cand[N],nc=0;for(int v=0;v<N;v++)if(!in[v]&&deg[v]<=2)cand[nc++]=v;
     if(!nc)break;int v=cand[rnd()%nc];doAdd(v);for(int k=0;k<6;k++){int u=nb[v][k];if(in[u]&&deg[u]>=3)doRem(u);}}
   else if(r<0.9){int c2[N],m=0;for(int v=0;v<N;v++)if(in[v])c2[m++]=v;if(m)doRem(c2[rnd()%m]);}
   else{for(int t=0;t<2;t++){int c2[N],m=0;for(int v=0;v<N;v++)if(in[v])c2[m++]=v;if(m)doRem(c2[rnd()%m]);}}
   /* greedy completion, prefer vertices with more S-neighbours (grows components) */
   int ch=1;
   while(ch){ch=0;int c4[N],nc=0;for(int v=0;v<N;v++)if(feas(v))c4[nc++]=v;
     for(int i=0;i<nc;i++){int j=i+rnd()%(nc-i);int t=c4[i];c4[i]=c4[j];c4[j]=t;}
     for(int i=1;i<nc;i++){int v=c4[i],j=i-1;while(j>=0&&deg[c4[j]]<deg[v]){c4[j+1]=c4[j];j--;}c4[j+1]=v;}
     for(int i=0;i<nc;i++)if(feas(c4[i])){doAdd(c4[i]);ch=1;}}
   int L=largest(in,comp);
   if(L>bestL){bestL=L;memcpy(bestS,in,sizeof(in));fprintf(stderr,"L=%d tot=%d\n",L,size_);}
   if(L>bestL-2)stall=0;else stall++;
  }
 }
 {FILE*g=fopen("set2.txt","w");for(int v=0;v<N;v++)if(bestS[v])fprintf(g,"%d %d %d\n",v/(NY*NZ),(v/NZ)%NY,v%NZ);fclose(g);}
 /* output largest component as an ordered path */
 largest(bestS,comp);
 static int d2[N];memset(d2,0,sizeof(d2));for(int i=0;i<bestL;i++){int v=comp[i];for(int k=0;k<6;k++)if(bestS[nb[v][k]])d2[v]++;}
 int cur=-1;for(int i=0;i<bestL;i++)if(d2[comp[i]]<=1){cur=comp[i];break;}
 if(cur<0)cur=comp[0];
 FILE*f=fopen("path2.txt","w");int prev=-1,v=cur;
 for(int i=0;i<bestL;i++){fprintf(f,"%d %d %d\n",v/(NY*NZ),(v/NZ)%NY,v%NZ);
   int nx=-1;for(int k=0;k<6;k++){int w=nb[v][k];if(bestS[w]&&w!=prev){nx=w;break;}}prev=v;v=nx;if(v<0)break;}
 fclose(f);fprintf(stderr,"BEST %d\n",bestL);return 0;}
