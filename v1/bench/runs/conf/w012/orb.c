#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#define N 504
#define DX 7
#define DY 8
#define DZ 9
static int R,cyc;
static int nb[N][6],cx[N],cy[N],cz[N];
static int img[N][64];
static unsigned char inp[N],bad[N],okg[64];
static int cnt[N];
static short dq[N][N];
static int p[N+8],L,K;
static unsigned long long rs=88172645463325252ULL;
static inline unsigned rnd(void){rs^=rs<<13;rs^=rs>>7;rs^=rs<<17;return (unsigned)(rs>>16);}
static inline void add(int u){for(int k=0;k<R;k++){int v=img[u][k];inp[v]=1;for(int j=0;j<6;j++)cnt[nb[v][j]]++;}}
static inline void del(int u){for(int k=0;k<R;k++){int v=img[u][k];inp[v]=0;for(int j=0;j<6;j++)cnt[nb[v][j]]--;}}
static inline int cd(int a,int b,int D){int d=a-b;if(d<0)d=-d;return d<D-d?d:D-d;}
static inline int tdist(int a,int b){return cd(cx[a],cx[b],DX)+cd(cy[a],cy[b],DY)+cd(cz[a],cz[b],DZ);}
static int gcd(int a,int b){while(b){int t=a%b;a=b;b=t;}return a;}
static int S,Tg,maxd,nodes,budget,bl,nties,nalt,al,tmin,bK,aK;
static int rt[80],brt[80],art[80];
static int brt2[N+8],st2[N+8];
static void dfs(int e,int depth){
  int ord[6]={0,1,2,3,4,5};
  for(int j=5;j>0;j--){int k=rnd()%(j+1);int t=ord[j];ord[j]=ord[k];ord[k]=t;}
  for(int jj=0;jj<6;jj++){
    if(nodes>=budget)return;
    int u=nb[e][ord[jj]];
    if(inp[u]||bad[u])continue;
    if(cnt[u]==2&&dq[u][Tg]==1){
      int len=depth+1;
      if(len>=bl||len>=tmin){
        int k=0;
        if(cyc){for(k=0;k<R;k++)if(tdist(u,img[Tg][k])==1)break;if(k>=R||!okg[k])continue;}
        if(len>bl){bl=len;nties=1;memcpy(brt,rt,depth*sizeof(int));brt[depth]=u;bK=k;}
        else if(len==bl){nties++;if(rnd()%nties==0){memcpy(brt,rt,depth*sizeof(int));brt[depth]=u;bK=k;}}
        if(len>=tmin){nalt++;if(rnd()%nalt==0){memcpy(art,rt,depth*sizeof(int));art[depth]=u;al=len;aK=k;}}
      }
    }else if(cnt[u]==1&&depth+1<maxd&&depth+dq[u][Tg]<=maxd){
      nodes++;rt[depth]=u;add(u);dfs(u,depth+1);del(u);
    }
  }
}
static int altp=60;
static int reroute(int i,int t,int Tv,int tailStart){
  int old[80];
  for(int k=0;k<t;k++){old[k]=p[i+1+k];del(old[k]);}
  Tg=Tv;S=p[i];bl=-1;nties=0;nalt=0;al=-1;nodes=0;tmin=t-2;if(tmin<1)tmin=1;
  dfs(S,0);
  int use=-1;int*src=0;int kk=0;
  if(nalt>0&&rnd()%altp==0){src=art;use=al;kk=aK;}
  else if(bl>=t){src=brt;use=bl;kk=bK;}
  if(use<0){for(int k=0;k<t;k++)add(old[k]);return 0;}
  int tail=L-tailStart;
  memmove(p+i+1+use,p+tailStart,tail*sizeof(int));
  for(int k=0;k<use;k++){p[i+1+k]=src[k];add(src[k]);}
  L=i+1+use+tail;if(cyc)K=kk;return 1;
}
static void dfs2(int e,int depth){
  if(depth>bl||(depth==bl&&rnd()%4==0)){bl=depth;memcpy(brt2,st2,depth*sizeof(int));}
  int c[6],key[6],nc=0;
  for(int j=0;j<6;j++){int u=nb[e][j];if(inp[u]||cnt[u]!=1)continue;
    int f=0;for(int q=0;q<6;q++){int w=nb[u][q];if(!inp[w]&&cnt[w]==0)f++;}
    int ky=(f==0?7:f)*4+rnd()%6;int k=nc++;
    while(k>0&&key[k-1]>ky){key[k]=key[k-1];c[k]=c[k-1];k--;}
    key[k]=ky;c[k]=u;}
  for(int j=0;j<nc;j++){if(nodes>=budget)return;int u=c[j];nodes++;st2[depth]=u;add(u);dfs2(u,depth+1);del(u);}
}
static void writebest(const char*fn){
  FILE*f=fopen(fn,"w");if(!f)return;
  int tot=cyc?R*L-1:L;
  for(int n=0;n<tot;n++){int v=img[p[n%L]][(K*(n/L))%R];fprintf(f,"%d %d %d\n",cx[v],cy[v],cz[v]);}
  fclose(f);
}
int main(int argc,char**argv){
  /* args: sx ax sy ay sz az cyc secs seed out [altp] [seedfile] */
  int sx=atoi(argv[1]),ax=atoi(argv[2]),sy=atoi(argv[3]),ay=atoi(argv[4]),sz=atoi(argv[5]),az=atoi(argv[6]);
  cyc=atoi(argv[7]);double secs=atof(argv[8]);
  rs^=(unsigned long long)atoi(argv[9])*0x9E3779B97F4A7C15ULL;for(int i=0;i<20;i++)rnd();
  const char*fn=argv[10];
  if(argc>11)altp=atoi(argv[11]);
  for(int x=0;x<DX;x++)for(int y=0;y<DY;y++)for(int z=0;z<DZ;z++){int v=(x*DY+y)*DZ+z;cx[v]=x;cy[v]=y;cz[v]=z;
    nb[v][0]=(((x+1)%DX)*DY+y)*DZ+z;nb[v][1]=(((x+DX-1)%DX)*DY+y)*DZ+z;
    nb[v][2]=(x*DY+(y+1)%DY)*DZ+z;nb[v][3]=(x*DY+(y+DY-1)%DY)*DZ+z;
    nb[v][4]=(x*DY+y)*DZ+(z+1)%DZ;nb[v][5]=(x*DY+y)*DZ+(z+DZ-1)%DZ;}
  static int g[N];
  for(int v=0;v<N;v++){int x=((sx*cx[v]+ax)%DX+DX)%DX,y=((sy*cy[v]+ay)%DY+DY)%DY,z=((sz*cz[v]+az)%DZ+DZ)%DZ;g[v]=(x*DY+y)*DZ+z;}
  /* order */
  R=0;{static int cur[N];for(int v=0;v<N;v++)cur[v]=v;
    for(int k=1;k<=64;k++){int id=1;for(int v=0;v<N;v++){cur[v]=g[cur[v]];if(cur[v]!=v)id=0;}if(id){R=k;break;}}}
  if(!R||R>64){printf("bad group\n");return 1;}
  int nbad=0;
  for(int v=0;v<N;v++){int c=v;bad[v]=0;for(int k=0;k<R;k++){img[v][k]=c;if(k>0&&tdist(v,c)<=1)bad[v]=1;c=g[c];}nbad+=bad[v];}
  for(int k=0;k<R;k++)okg[k]=(gcd(k,R)==1);
  for(int a=0;a<N;a++)for(int b=0;b<N;b++){int m=99;for(int k=0;k<R;k++){int d=tdist(a,img[b][k]);if(d<m)m=d;}dq[a][b]=m;}
  clock_t t0=clock();int best=0;long moves=0;K=0;
  if(cyc){
    int tries;
    for(tries=0;tries<2000;tries++){
      memset(inp,0,sizeof inp);memset(cnt,0,sizeof cnt);
      p[0]=rnd()%N;p[1]=nb[p[0]][rnd()%6];L=2;
      if(bad[p[0]]||bad[p[1]])continue;
      add(p[0]);if(cnt[p[1]]!=1||inp[p[1]])continue;add(p[1]);
      maxd=24;budget=200000;
      if(reroute(1,0,p[0],2))break;
    }
    if(tries>=2000){printf("no initial cycle R=%d nbad=%d\n",R,nbad);return 1;}
  }else{
    memset(inp,0,sizeof inp);memset(cnt,0,sizeof cnt);L=0;
    if(argc>12){FILE*f=fopen(argv[12],"r");int x,y,z;while(f&&fscanf(f,"%d %d %d",&x,&y,&z)==3){p[L]=(x*DY+y)*DZ+z;add(p[L]);L++;}if(f)fclose(f);}
    if(L==0){p[0]=rnd()%N;L=1;add(p[0]);}
  }
  static int tmp[N+8];
  for(;;){
    if((moves&63)==0&&(double)(clock()-t0)/CLOCKS_PER_SEC>secs)break;
    moves++;
    static const int tms[3]={3,6,10};
    int tm=tms[rnd()%3];
    if(cyc){
      int o=rnd()%L,rev=rnd()&1;
      for(int k=0;k<L;k++)tmp[k]=(k<L-o)?p[o+k]:img[p[k-(L-o)]][K];
      if(rev){for(int k=0;k<L;k++)p[k]=tmp[L-1-k];K=(R-K)%R;}else memcpy(p,tmp,L*sizeof(int));
      int t=1+rnd()%tm;if(t>L-2)t=L-2;if(t<1)continue;
      int m=L-t;
      int r=rnd()%100;maxd=t+(r<70?2:(r<90?4:0));budget=3000;
      reroute(m-1,t,p[0],L);
    }else{
      if(L<5||rnd()%100<25){
        if(rnd()&1){for(int k=0;k<L/2;k++){int q=p[k];p[k]=p[L-1-k];p[L-1-k]=q;}}
        int t=rnd()%9;if(t>L-1)t=L-1;
        for(int k=0;k<t;k++)del(p[L-1-k]);
        bl=-1;nodes=0;budget=400;dfs2(p[L-t-1],0);
        int nl=L-t+bl;
        if(nl>=L||(rnd()%60==0&&nl>=L-2)){for(int k=0;k<bl;k++){p[L-t+k]=brt2[k];add(brt2[k]);}L=nl;}
        else{for(int k=0;k<t;k++)add(p[L-1-k]);}
      }else{
        int t=1+rnd()%tm;if(t>L-2)t=L-2;
        int i=rnd()%(L-t-1);
        int r=rnd()%100;maxd=t+(r<70?2:(r<90?4:0));budget=3000;
        reroute(i,t,p[i+t+1],i+t+1);
      }
    }
    if(L>best){best=L;writebest(fn);}
  }
  printf("R=%d nbad=%d cyc=%d bestL=%d score=%d moves=%ld curL=%d\n",R,nbad,cyc,best,cyc?R*best-1:best,moves,L);
  return 0;
}
