#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
static int NX=7,NY=8,NZ=9,NV;
static int *adj;
#define A(v,k) adj[(v)*6+(k)]
static inline int vid(int x,int y,int z){return (x*NY+y)*NZ+z;}
unsigned long long rs=88172645463325252ULL;
static inline unsigned long long rnd(){rs^=rs<<13;rs^=rs>>7;rs^=rs<<17;return rs;}
static inline int rndi(int n){return (int)(rnd()%(unsigned)n);}
void build(){NV=NX*NY*NZ;adj=malloc(sizeof(int)*NV*6);
 for(int x=0;x<NX;x++)for(int y=0;y<NY;y++)for(int z=0;z<NZ;z++){int v=vid(x,y,z),d=0;
  A(v,d++)=vid((x+1)%NX,y,z);A(v,d++)=vid((x+NX-1)%NX,y,z);
  A(v,d++)=vid(x,(y+1)%NY,z);A(v,d++)=vid(x,(y+NY-1)%NY,z);
  A(v,d++)=vid(x,y,(z+1)%NZ);A(v,d++)=vid(x,y,(z+NZ-1)%NZ);}}
#define NW 8
typedef struct { unsigned long long b[NW]; int cur,len,free_,node,score; } St;
static St *cs,*ns;
int W,CAP;
static inline int getbit(unsigned long long*b,int v){return (b[v>>6]>>(v&63))&1;}
static inline void setbit(unsigned long long*b,int v){b[v>>6]|=1ULL<<(v&63);}
int bestm=0;int bestpath[600];
// node pool
int *pn,*pv,*pncap=0,*pncnt=0; long poolcap=0,poolused=0;
static int *nbuf,*vbuf;
void saveBest(){FILE*f=fopen("best.txt","w");
 for(int i=0;i<bestm;i++){int v=bestpath[i];fprintf(f,"%d %d %d\n",v/(NY*NZ),(v/NZ)%NY,v%NZ);}fclose(f);}
void extract(int node,int len,int*out){int i=len-1;while(node>=0){out[i--]=pv[node];node=pn[node];}}
#define HS (1<<23)
static int *htab;
static inline unsigned long long hkey(unsigned long long*b,int cur){unsigned long long h=1469598103934665603ULL;
 for(int i=0;i<NW;i++){h^=b[i];h*=1099511628211ULL;}h^=cur;h*=1099511628211ULL;return h;}
int main(int argc,char**argv){
 W=atoi(argv[1]);double tlim=atof(argv[2]);rs=strtoull(argv[3],0,10)*2654435761ULL+1234567ULL;if(!rs)rs=1;
 int scoremode=argc>4?atoi(argv[4]):0;int noise=argc>5?atoi(argv[5]):0;
 CAP=W*3;
 build();
 cs=malloc(sizeof(St)*W); ns=malloc(sizeof(St)*CAP);
 htab=malloc(sizeof(int)*HS);
 poolcap=200000000L; // 200M nodes*8B = 1.6GB too much; use 40M
 poolcap=40000000L;
 pn=malloc(sizeof(int)*poolcap); pv=malloc(sizeof(int)*poolcap);
 int *idx=malloc(sizeof(int)*CAP);
 clock_t t0=clock();
 int rounds=0;
 while((double)(clock()-t0)/CLOCKS_PER_SEC<tlim){
  rounds++;
  for(int i=0;i<HS;i++)htab[i]=-1;
  poolused=0;
  int nc=0;
  for(int s=0;s<NV;s++){St*st=&cs[nc];memset(st->b,0,sizeof(st->b));setbit(st->b,s);
   st->cur=s;st->len=1;st->free_=NV-1-6;
   pn[poolused]=-1;pv[poolused]=s;st->node=poolused;poolused++;
   st->score=0;nc++;}
  int iters=0;
  while(1){
   iters++;
   int nn=0;
   for(int i=0;i<nc&&nn<CAP;i++){
    St*st=&cs[i];
    int cur=st->cur;
    for(int k=0;k<6;k++){
     int w=A(cur,k);
     if(getbit(st->b,w))continue;
     int vis=0;
     for(int j=0;j<6;j++)if(getbit(st->b,A(w,j)))vis++;
     if(vis!=1)continue;
     if(nn>=CAP)break;
     if(poolused>=poolcap)break;
     int sc=0;
     for(int q=0;q<6;q++){int u=A(w,q);if(getbit(st->b,u))continue;int vv=0;
       for(int j=0;j<6;j++)if(getbit(st->b,A(u,j)))vv++;if(vv==0)sc++;}
     St*t=&ns[nn];
     memcpy(t->b,st->b,sizeof(st->b));setbit(t->b,w);
     t->cur=w;t->len=st->len+1;t->free_=st->free_-sc;
     pn[poolused]=st->node;pv[poolused]=w;t->node=poolused;poolused++;
     long s=t->free_*100;
     if(scoremode==1) s += -sc*30;
     else if(scoremode==2) s += (6-sc)*10;
     else if(scoremode==3) s = t->free_*1000 - sc*100 + (6-sc)*7;
     if(noise) s+=rndi(noise+1);
     if(s>2000000000L)s=2000000000L; if(s<-2000000000L)s=-2000000000L;
     t->score=(int)s;
     unsigned long long h=hkey(t->b,w)%HS;
     int found=0;
     while(htab[h]>=0){int ii=htab[h];
       if(ns[ii].cur==w&&memcmp(ns[ii].b,t->b,sizeof(t->b))==0){found=1;break;}h=(h+1)%HS;}
     if(found){poolused--;continue;}
     htab[h]=nn;nn++;
    }
   }
   if(nn==0)break;
   for(int i=0;i<nn;i++) if(ns[i].len>bestm){bestm=ns[i].len;extract(ns[i].node,bestm,bestpath);saveBest();fprintf(stderr,"best %d\n",bestm);}
   if(nn<=W){ for(int i=0;i<nn;i++)cs[i]=ns[i]; nc=nn; }
   else{
    for(int i=0;i<nn;i++)idx[i]=i;
    int lo=0,hi=nn-1,target=W-1;
    while(lo<hi){int p=ns[idx[(lo+hi)>>1]].score;int i=lo,j=hi;
     while(i<=j){while(ns[idx[i]].score>p)i++;while(ns[idx[j]].score<p)j--;
      if(i<=j){int t=idx[i];idx[i]=idx[j];idx[j]=t;i++;j--;}}
     if(target<=j)hi=j;else if(target>=i)lo=i;else break;}
    for(int i=0;i<W;i++)cs[i]=ns[idx[i]];
    nc=W;
   }
  }
  fprintf(stderr,"round %d best %d iters %d\n",rounds,bestm,iters);
 }
 printf("best %d rounds %d\n",bestm,rounds);return 0;}
