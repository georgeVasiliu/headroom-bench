#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#define N 504
static int nx=7,ny=8,nz=9;
static int id[7][8][9];
static int adj[N][6];
static void build(void){int c=0;
 for(int x=0;x<nx;x++)for(int y=0;y<ny;y++)for(int z=0;z<nz;z++)id[x][y][z]=c++;
 for(int x=0;x<nx;x++)for(int y=0;y<ny;y++)for(int z=0;z<nz;z++){int v=id[x][y][z],k=0;
  adj[v][k++]=id[(x+1)%nx][y][z];adj[v][k++]=id[(x+nx-1)%nx][y][z];
  adj[v][k++]=id[x][(y+1)%ny][z];adj[v][k++]=id[x][(y+ny-1)%ny][z];
  adj[v][k++]=id[x][y][(z+1)%nz];adj[v][k++]=id[x][y][(z+nz-1)%nz];}}
typedef struct{unsigned long long u[8];unsigned short e1,e2;int sc;}St;
static St *cur,*nxt;
static int *par,*mv; static int *cpar[600],*cmv[600];
static unsigned long long rs=88172645463325252ULL;
static unsigned long long rnd(void){rs^=rs<<13;rs^=rs>>7;rs^=rs<<17;return rs;}
static inline int inU(const unsigned long long*u,int v){return (u[v>>6]>>(v&63))&1;}
static inline void setU(unsigned long long*u,int v){u[v>>6]|=1ULL<<(v&63);}
static int legal(const unsigned long long*u,int e,int w){
 for(int k=0;k<6;k++){int x=adj[w][k];if(x==e)continue;if(inU(u,x))return 0;}return 1;}
static int mob(const unsigned long long*u,int e){
 int n=0;for(int k=0;k<6;k++){int w=adj[e][k];if(inU(u,w))continue;if(legal(u,e,w))n++;}return n;}
static int onward(const unsigned long long*u,int e,int w){
 unsigned long long u2[8];memcpy(u2,u,64);setU(u2,w);int n=0;
 for(int k=0;k<6;k++){int y=adj[w][k];if(inU(u2,y))continue;if(legal(u2,w,y))n++;}return n;}
static int bestlen=0,bestpath[N];
static void save(const char*fn,int*p,int len){FILE*f=fopen(fn,"w");
 for(int i=0;i<len;i++){int v=p[i],z=v%nz,t=v/nz,y=t%ny,x=t/ny;fprintf(f,"%d %d %d\n",x,y,z);}fclose(f);}
static int *pathbuf;
static void reconstruct(int lev,int idx){
 int *p=pathbuf;int n=0;int L=lev;
 while(lev>0){p[n++]=mv[lev*4096*4+0];/*placeholder*/break;}
}
int main(int argc,char**argv){
 build();
 double secs=argc>1?atof(argv[1]):8;int W=argc>2?atoi(argv[2]):3000;int mode=argc>3?atoi(argv[3]):0;
 int noise=argc>4?atoi(argv[4]):0;
 rs^=(unsigned long long)time(NULL)*2654435761ULL;
 int CAP=W*10+10;
 cur=malloc(sizeof(St)*W);nxt=malloc(sizeof(St)*CAP);
 int *sc=malloc(sizeof(int)*CAP);int *idx=malloc(sizeof(int)*CAP);
 for(int l=0;l<600;l++){cpar[l]=malloc(sizeof(int)*W);cmv[l]=malloc(sizeof(int)*W);}
 clock_t t0=clock();long long runs=0;
 while((double)(clock()-t0)/CLOCKS_PER_SEC<secs){
  runs++;
  int nc=1;int st=rnd()%N;memset(&cur[0],0,sizeof(St));setU(cur[0].u,st);cur[0].e1=cur[0].e2=st;cur[0].sc=0;
  int lev=0;int bestlev=1;int bestidx=0;
  while(1){
   int cn=0;
   for(int i=0;i<nc;i++){
    St*s=&cur[i];
    for(int side=0;side<2;side++){
     int e=side?s->e2:s->e1; if(side==1&&s->e1==s->e2)break;
     for(int k=0;k<6;k++){int w=adj[e][k];if(inU(s->u,w))continue;if(!legal(s->u,e,w))continue;
      St*c=&nxt[cn];memcpy(c->u,s->u,64);setU(c->u,w);
      c->e1=side?e:w;c->e2=side?s->e1:s->e2;
      int o=side?c->e2:c->e1;
      int s1;
      if(mode==0)s1=mob(c->u,c->e1)+mob(c->u,c->e2);
      else if(mode==1)s1=-(mob(c->u,c->e1)+mob(c->u,c->e2));
      else if(mode==2)s1=0;
      else s1=onward(s->u,e,w)*4+mob(c->u,c->e1)+mob(c->u,c->e2);
      if(noise)s1+= (int)(rnd()%(unsigned)(noise+1));
      c->sc=s1;
      cpar[lev+1][cn]=i;cmv[lev+1][cn]=w;
      cn++;
     }
    }
   }
   if(cn==0)break;
   // select top W by sc
   for(int i=0;i<cn;i++)idx[i]=i;
   int keep=cn<W?cn:W;
   // partial selection via simple count threshold: use qsort-free approach
   // insertion into small list? use nth element via quickselect on sc
   {int lo=0,hi=cn-1;int target=keep-1;
    while(lo<hi){int p=sc[idx[(lo+hi)/2]];int a=lo,b=hi;
     while(a<=b){while(sc[idx[a]]>p)a++;while(sc[idx[b]]<p)b--;if(a<=b){int t=idx[a];idx[a]=idx[b];idx[b]=t;a++;b--;}}
     if(target<=b)hi=b;else if(target>=a)lo=a;else break;}}
   for(int i=0;i<keep;i++){cur[i]=nxt[idx[i]];cpar[lev+1][i]=cpar[lev+1][idx[i]];cmv[lev+1][i]=cmv[lev+1][idx[i]];}
   nc=keep;lev++;
   if(nc>bestlev){bestlev=nc;}
  }
  int L=lev+1;
  if(L>bestlen){
   bestlen=L;int idx0=0;
   // find state with max mobility as endpoint choice: just take idx0
   int p[N];int n=0;p[n++]=cur[0].e1;int ci=idx0;int l=lev;
   while(l>0){p[n++]=cmv[l][ci];ci=cpar[l][ci];l--;}
   // p is reversed order (from end backwards) : last appended is start
   for(int i=0;i<n/2;i++){int t=p[i];p[i]=p[n-1-i];p[n-1-i]=t;}
   memcpy(bestpath,p,sizeof(int)*n);save("/work/bestb.txt",bestpath,bestlen);
   printf("best %d run %lld\n",bestlen,runs);fflush(stdout);
  }
 }
 printf("final %d runs %lld\n",bestlen,runs);return 0;}
