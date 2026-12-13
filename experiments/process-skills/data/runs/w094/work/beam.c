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
typedef struct { unsigned long long b[NW]; int cur; int len; int free_; int score; int path[512]; } St;
static St *cs,*ns;
int W;
int *pos;
static inline int getbit(unsigned long long*b,int v){return (b[v>>6]>>(v&63))&1;}
static inline void setbit(unsigned long long*b,int v){b[v>>6]|=1ULL<<(v&63);}
int bestm=0;int bestpath[512];
void saveBest(){FILE*f=fopen("best.txt","w");
 for(int i=0;i<bestm;i++){int v=bestpath[i];fprintf(f,"%d %d %d\n",v/(NY*NZ),(v/NZ)%NY,v%NZ);}fclose(f);}
// hash for dedupe
#define HS (1<<22)
static int *htab; static unsigned long long hgen=0;
static unsigned long long hkey(unsigned long long*b,int cur){unsigned long long h=1469598103934665603ULL;
 for(int i=0;i<NW;i++){h^=b[i];h*=1099511628211ULL;} h^=cur; h*=1099511628211ULL; return h;}
int main(int argc,char**argv){
 W=atoi(argv[1]); double tlim=atof(argv[2]); rs=strtoull(argv[3],0,10)*2654435761ULL+1234567ULL;if(!rs)rs=1;
 int scoremode=argc>4?atoi(argv[4]):0; int noise=argc>5?atoi(argv[5]):0;
 build();
 cs=malloc(sizeof(St)*W*6); ns=malloc(sizeof(St)*W*6);
 htab=malloc(sizeof(int)*HS);
 for(int i=0;i<HS;i++)htab[i]=-1;
 pos=malloc(sizeof(int)*NV);
 clock_t t0=clock();
 // initial states: each vertex
 int nc=0;
 for(int s=0;s<NV;s++){
  St*st=&cs[nc]; memset(st->b,0,sizeof(st->b)); setbit(st->b,s); st->cur=s; st->len=1; st->free_=NV-1-6; st->path[0]=s; st->score=0; nc++;
 }
 int rounds=0;
 while((double)(clock()-t0)/CLOCKS_PER_SEC<tlim){
  rounds++;
  for(int i=0;i<HS;i++)htab[i]=-1;
  nc=NV; // all vertices as starts
  // rebuild starts
  nc=0;
  for(int s=0;s<NV;s++){St*st=&cs[nc];memset(st->b,0,sizeof(st->b));setbit(st->b,s);st->cur=s;st->len=1;st->free_=NV-1-6;st->path[0]=s;nc++;}
  int prevlen=1;
  while(1){
   // generate next
   int nn=0;
   int limit=W*6;
   for(int i=0;i<nc;i++){
    St*st=&cs[i];
    int cur=st->cur;
    for(int k=0;k<6;k++){
     int w=A(cur,k);
     if(getbit(st->b,w))continue;
     int vis=0;
     for(int j=0;j<6;j++)if(getbit(st->b,A(w,j)))vis++;
     if(vis!=1)continue;
     // freecnt
     int sc=0;
     for(int q=0;q<6;q++){int u=A(w,q);if(getbit(st->b,u))continue;int vv=0;
       for(int j=0;j<6;j++)if(getbit(st->b,A(u,j)))vv++; if(vv==0)sc++;}
     if(nn>=limit)break;
     St*t=&ns[nn];
     memcpy(t->b,st->b,sizeof(st->b)); setbit(t->b,w);
     t->cur=w; t->len=st->len+1; t->free_=st->free_-sc;
     memcpy(t->path,st->path,sizeof(int)*st->len); t->path[st->len]=w;
     // score
     long s = t->free_*100 + (scoremode==1? -sc*10:0);
     if(noise) s += rndi(noise+1);
     t->score=(int)(s>2000000000?2000000000:(s<-2000000000?-2000000000:s));
     // dedupe
     unsigned long long h=hkey(t->b,w)%HS;
     int found=0;
     while(htab[h]>=0){ int idx=htab[h]; if(ns[idx].cur==w&&memcmp(ns[idx].b,t->b,sizeof(t->b))==0){found=1;break;} h=(h+1)%HS; }
     if(found)continue;
     htab[h]=nn; nn++;
    }
   }
   if(nn==0)break;
   // update best
   if(ns[0].len>bestm){ }
   // find max len (all same) -> just take any
   // pick best among ns
   for(int i=0;i<nn;i++){ if(ns[i].len>bestm){bestm=ns[i].len;memcpy(bestpath,ns[i].path,sizeof(int)*bestm);saveBest();fprintf(stderr,"best %d\n",bestm);} }
   if(nn<=W){ St*tmp=cs;cs=ns;ns=tmp; nc=nn; }
   else{
    // partial sort: select top W by score
    // simple: use nth_element-like via qsort on indices
    // build index array
    static int *idx=0; if(!idx)idx=malloc(sizeof(int)*W*6);
    for(int i=0;i<nn;i++)idx[i]=i;
    // quickselect
    int lo=0,hi=nn-1,target=W-1;
    while(lo<hi){int p=ns[idx[(lo+hi)/2]].score;int i=lo,j=hi;
      while(i<=j){while(ns[idx[i]].score>p)i++;while(ns[idx[j]].score<p)j--;
        if(i<=j){int t=idx[i];idx[i]=idx[j];idx[j]=t;i++;j--;}}
      if(target<=j)hi=j;else if(target>=i)lo=i;else break;}
    // move top W into cs
    for(int i=0;i<W;i++)memcpy(&cs[i],&ns[idx[i]],sizeof(St));
    nc=W;
   }
   if(nc>W)nc=W;
  }
  fprintf(stderr,"round %d done, best %d\n",rounds,bestm);
 }
 printf("best %d rounds %d\n",bestm,rounds);return 0;}
