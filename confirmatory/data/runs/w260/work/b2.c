#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#define N 504
static int nx=7,ny=8,nz=9,id[7][8][9],adj[N][6];
static void build(void){int c=0;
 for(int x=0;x<nx;x++)for(int y=0;y<ny;y++)for(int z=0;z<nz;z++)id[x][y][z]=c++;
 for(int x=0;x<nx;x++)for(int y=0;y<ny;y++)for(int z=0;z<nz;z++){int v=id[x][y][z],k=0;
  adj[v][k++]=id[(x+1)%nx][y][z];adj[v][k++]=id[(x+nx-1)%nx][y][z];
  adj[v][k++]=id[x][(y+1)%ny][z];adj[v][k++]=id[x][(y+ny-1)%ny][z];
  adj[v][k++]=id[x][y][(z+1)%nz];adj[v][k++]=id[x][y][(z+nz-1)%nz];}}
typedef struct{unsigned long long u[8];unsigned char c[N];unsigned short e1,e2;int sc;}St;
static St*cur,*nxt,*nb;
static int **cpar,**cmv,W;
static unsigned long long rs=88172645463325252ULL;
static unsigned long long rnd(void){rs^=rs<<13;rs^=rs>>7;rs^=rs<<17;return rs;}
static inline int inU(const unsigned long long*u,int v){return (u[v>>6]>>(v&63))&1;}
static inline void setU(unsigned long long*u,int v){u[v>>6]|=1ULL<<(v&63);}
static int bestlen=0,bestpath[N];
static void save(const char*fn,int*p,int len){FILE*f=fopen(fn,"w");
 for(int i=0;i<len;i++){int v=p[i],z=v%nz,t=v/nz,y=t%ny,x=t/ny;fprintf(f,"%d %d %d\n",x,y,z);}fclose(f);}
int main(int argc,char**argv){
 build();double secs=argc>1?atof(argv[1]):8;W=argc>2?atoi(argv[2]):2000;int mode=argc>3?atoi(argv[3]):0;int noise=argc>4?atoi(argv[4]):0;
 rs^=(unsigned long long)time(NULL)*2654435761ULL;
 int CAP=W*12+30;
 cpar=malloc(sizeof(int*)*600);cmv=malloc(sizeof(int*)*600);
 for(int l=0;l<600;l++){cpar[l]=malloc(4*CAP);cmv[l]=malloc(4*CAP);}
 cur=malloc(sizeof(St)*W);nb=malloc(sizeof(St)*W);nxt=malloc(sizeof(St)*CAP);
 int *idx=malloc(4*CAP);
 clock_t t0=clock();long long runs=0;
 while((double)(clock()-t0)/CLOCKS_PER_SEC<secs){
  runs++;int nc=1;int st=rnd()%N;St*s=&cur[0];memset(s,0,sizeof(St));setU(s->u,st);
  s->e1=s->e2=st;for(int k=0;k<6;k++)s->c[adj[st][k]]=1;
  int lev=0;
  while(1){
   int cn=0;
   for(int i=0;i<nc;i++){
    St*p=&cur[i];
    for(int side=0;side<2;side++){
     int e=side?p->e2:p->e1;if(side&&p->e1==p->e2)break;
     for(int k=0;k<6;k++){int w=adj[e][k];if(inU(p->u,w))continue;
      int ok=1;for(int j=0;j<6;j++){int x=adj[w][j];if(x==e)continue;if(inU(p->u,x)){ok=0;break;}}
      if(!ok)continue;
      St*c=&nxt[cn];c->u[0]=p->u[0];c->u[1]=p->u[1];c->u[2]=p->u[2];c->u[3]=p->u[3];c->u[4]=p->u[4];c->u[5]=p->u[5];c->u[6]=p->u[6];c->u[7]=p->u[7];setU(c->u,w);
      c->e1=side?p->e1:w;c->e2=side?w:p->e2;
      int bl=0,mo=0,on=0;
      for(int j=0;j<6;j++){int x=adj[w][j];if(p->c[x]>=2)bl++;}
      // mobility of both ends
      int ends[2]={c->e1,c->e2};
      for(int t2=0;t2<2;t2++){int ee=ends[t2];if(t2&&c->e1==c->e2)break;
       for(int j=0;j<6;j++){int y=adj[ee][j];if(inU(c->u,y))continue;int ok2=1;
        for(int j2=0;j2<6;j2++){int x2=adj[y][j2];if(x2==ee)continue;if(inU(c->u,x2)){ok2=0;break;}}
        if(ok2)mo++;}}
      int sc;
      if(mode==0)sc=mo;else if(mode==1)sc=-mo;else if(mode==2)sc=0;
      else if(mode==3)sc=-bl*8+mo;
      else if(mode==4)sc=-bl;
      else sc=mo-bl*4;
      if(noise)sc+=(int)(rnd()%(unsigned)(noise+1));
      c->sc=sc;cpar[lev+1][cn]=i;cmv[lev+1][cn]=w;cn++;
     }
    }
   }
   if(cn==0)break;
   int keep=cn<W?cn:W;
   for(int i=0;i<cn;i++)idx[i]=i;
   {int lo=0,hi=cn-1,target=keep-1;
    while(lo<hi){int pv=nxt[idx[(lo+hi)/2]].sc;int a=lo,b=hi;
     while(a<=b){while(nxt[idx[a]].sc>pv)a++;while(nxt[idx[b]].sc<pv)b--;if(a<=b){int t=idx[a];idx[a]=idx[b];idx[b]=t;a++;b--;}}
     if(target<=b)hi=b;else if(target>=a)lo=a;else break;}}
   // rebuild c for kept children from parent c (cheap: copy parent then bump)
   static int tpar[100000],tmv[100000];
   for(int i=0;i<keep;i++){tpar[i]=cpar[lev+1][idx[i]];tmv[i]=cmv[lev+1][idx[i]];}
   for(int i=0;i<keep;i++){int ci=idx[i];int pi=tpar[i];int w=tmv[i];
    St*d=&nb[i];St*p=&cur[pi];
    memcpy(d->c,p->c,N);for(int j=0;j<6;j++)d->c[adj[w][j]]++;
    d->u[0]=nxt[ci].u[0];d->u[1]=nxt[ci].u[1];d->u[2]=nxt[ci].u[2];d->u[3]=nxt[ci].u[3];
    d->u[4]=nxt[ci].u[4];d->u[5]=nxt[ci].u[5];d->u[6]=nxt[ci].u[6];d->u[7]=nxt[ci].u[7];
    d->e1=nxt[ci].e1;d->e2=nxt[ci].e2;d->sc=nxt[ci].sc;
    cpar[lev+1][i]=pi;cmv[lev+1][i]=w;}
   for(int i=0;i<keep;i++){cpar[lev+1][i]=tpar[i];cmv[lev+1][i]=tmv[i];}
   {St*t=cur;cur=nb;nb=t;} nc=keep;lev++; if(runs==1&&getenv("DBG")){int pc=0;for(int q=0;q<8;q++)pc+=__builtin_popcountll(cur[0].u[q]);printf("lev %d nc %d cn %d pc0 %d e %d %d\n",lev,nc,cn,pc,cur[0].e1,cur[0].e2);}
  }
  int L=lev+1;
  if(L>bestlen){
   bestlen=L;
   int lastv=cmv[lev][0];int e=(cur[0].e1==lastv)?cur[0].e2:cur[0].e1;
   int p[N],n=0;p[n++]=e;int ci=0,l=lev;
   while(l>0){p[n++]=cmv[l][ci];ci=cpar[l][ci];l--;}
   for(int i=0;i<n/2;i++){int t=p[i];p[i]=p[n-1-i];p[n-1-i]=t;}
   if(n==L){memcpy(bestpath,p,sizeof(int)*n);save("/work/bestb.txt",bestpath,bestlen);}
   else{printf("recon mismatch %d %d\n",n,L);}
   printf("best %d run %lld\n",bestlen,runs);fflush(stdout);
  }
 }
 printf("final %d runs %lld\n",bestlen,runs);return 0;}
