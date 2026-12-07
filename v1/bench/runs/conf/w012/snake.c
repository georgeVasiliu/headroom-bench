#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#define MAXN 504
static int DX=7,DY,DZ,N,cyc,R;
static int nb[MAXN][6],cx[MAXN],cy[MAXN],cz[MAXN];
static unsigned char inp[MAXN];
static int cnt[MAXN],distT[MAXN];
static int p[MAXN+8],L;
static unsigned long long rs=88172645463325252ULL;
static inline unsigned rnd(void){rs^=rs<<13;rs^=rs>>7;rs^=rs<<17;return (unsigned)(rs>>16);}
static inline void add(int u){inp[u]=1;for(int j=0;j<6;j++)cnt[nb[u][j]]++;}
static inline void del(int u){inp[u]=0;for(int j=0;j<6;j++)cnt[nb[u][j]]--;}
static inline int cd(int a,int b,int D){int d=a-b;if(d<0)d=-d;return d<D-d?d:D-d;}
static inline int tdist(int a,int b){return cd(cx[a],cx[b],DX)+cd(cy[a],cy[b],DY)+cd(cz[a],cz[b],DZ);}
static inline int st(int a,int b,int D){int d=(b-a+D)%D;return d==0?0:(d==1?1:-1);}
static int S,Tg,maxd,nodes,budget,bl,nties,nalt,al,tmin;
static int rt[80],brt[80],art[80];
static int fsx,fsy,fsz;
static int brt2[MAXN+8];
static int windok(int depth,int u){
  int sx=fsx,sy=fsy,sz=fsz,prev=S;
  for(int k=0;k<=depth+1;k++){
    int v=(k<depth)?rt[k]:(k==depth?u:Tg);
    sx+=st(cx[prev],cx[v],DX);sy+=st(cy[prev],cy[v],DY);sz+=st(cz[prev],cz[v],DZ);prev=v;
  }
  int wy=sy/DY,wz=sz/DZ;
  return (DY==8||(wy&1))&&(DZ==9||(wz%3)!=0);
}
static void dfs(int e,int depth){
  int ord[6]={0,1,2,3,4,5};
  for(int j=5;j>0;j--){int k=rnd()%(j+1);int t=ord[j];ord[j]=ord[k];ord[k]=t;}
  for(int jj=0;jj<6;jj++){
    if(nodes>=budget)return;
    int u=nb[e][ord[jj]];
    if(inp[u])continue;
    if(cnt[u]==2&&distT[u]==1){
      int len=depth+1;
      if(len>=bl||len>=tmin){
        if(cyc&&!windok(depth,u))continue;
        if(len>bl){bl=len;nties=1;memcpy(brt,rt,depth*sizeof(int));brt[depth]=u;}
        else if(len==bl){nties++;if(rnd()%nties==0){memcpy(brt,rt,depth*sizeof(int));brt[depth]=u;}}
        if(len>=tmin){nalt++;if(rnd()%nalt==0){memcpy(art,rt,depth*sizeof(int));art[depth]=u;al=len;}}
      }
    }else if(cnt[u]==1&&depth+1<maxd&&depth+distT[u]<=maxd){
      nodes++;rt[depth]=u;add(u);dfs(u,depth+1);del(u);
    }
  }
}
static int reroute(int i,int t,int Tv,int tailStart){
  int old[80];
  for(int k=0;k<t;k++){old[k]=p[i+1+k];del(old[k]);}
  Tg=Tv;for(int u=0;u<N;u++)distT[u]=tdist(u,Tv);
  S=p[i];bl=-1;nties=0;nalt=0;al=-1;nodes=0;tmin=t-2;if(tmin<1)tmin=1;
  dfs(S,0);
  int use=-1;int*src=0;
  if(nalt>0&&rnd()%60==0){src=art;use=al;}
  else if(bl>=t){src=brt;use=bl;}
  if(use<0){for(int k=0;k<t;k++)add(old[k]);return 0;}
  int tail=L-tailStart;
  memmove(p+i+1+use,p+tailStart,tail*sizeof(int));
  for(int k=0;k<use;k++){p[i+1+k]=src[k];add(src[k]);}
  L=i+1+use+tail;return 1;
}
static int st2[MAXN+8];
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
  if(!cyc){for(int i=0;i<L;i++)fprintf(f,"%d %d %d\n",cx[p[i]],cy[p[i]],cz[p[i]]);}
  else{int x=cx[p[0]],y=cy[p[0]],z=cz[p[0]];int tot=R*L-1;
    for(int n=0;n<tot;n++){fprintf(f,"%d %d %d\n",x,y,z);int a=p[n%L],b=p[(n+1)%L];
      x=(x+st(cx[a],cx[b],DX)+7)%7;y=(y+st(cy[a],cy[b],DY)+8)%8;z=(z+st(cz[a],cz[b],DZ)+9)%9;}}
  fclose(f);
}
int main(int argc,char**argv){
  DY=atoi(argv[1]);DZ=atoi(argv[2]);cyc=atoi(argv[3]);double secs=atof(argv[4]);
  rs^=(unsigned long long)atoi(argv[5])*0x9E3779B97F4A7C15ULL;for(int i=0;i<20;i++)rnd();
  const char*fn=argv[6];
  N=DX*DY*DZ;R=(8/DY)*(9/DZ);
  for(int x=0;x<DX;x++)for(int y=0;y<DY;y++)for(int z=0;z<DZ;z++){int v=(x*DY+y)*DZ+z;cx[v]=x;cy[v]=y;cz[v]=z;
    nb[v][0]=(((x+1)%DX)*DY+y)*DZ+z;nb[v][1]=(((x+DX-1)%DX)*DY+y)*DZ+z;
    nb[v][2]=(x*DY+(y+1)%DY)*DZ+z;nb[v][3]=(x*DY+(y+DY-1)%DY)*DZ+z;
    nb[v][4]=(x*DY+y)*DZ+(z+1)%DZ;nb[v][5]=(x*DY+y)*DZ+(z+DZ-1)%DZ;}
  clock_t t0=clock();int best=0;long moves=0;
  if(cyc){
    for(int tries=0;;tries++){
      memset(inp,0,sizeof inp);memset(cnt,0,sizeof cnt);
      p[0]=rnd()%N;p[1]=nb[p[0]][rnd()%6];L=2;add(p[0]);add(p[1]);
      fsx=st(cx[p[0]],cx[p[1]],DX);fsy=st(cy[p[0]],cy[p[1]],DY);fsz=st(cz[p[0]],cz[p[1]],DZ);
      maxd=24;budget=300000;
      if(reroute(1,0,p[0],2))break;
      if(tries>50){printf("no initial cycle\n");return 1;}
    }
  }else{memset(inp,0,sizeof inp);memset(cnt,0,sizeof cnt);p[0]=rnd()%N;L=1;add(p[0]);}
  static int tmp[MAXN+8];
  for(;;){
    if((moves&63)==0&&(double)(clock()-t0)/CLOCKS_PER_SEC>secs)break;
    moves++;
    static const int tms[3]={3,6,10};
    int tm=tms[rnd()%3];
    if(cyc){
      int o=rnd()%L,rev=rnd()&1;
      for(int k=0;k<L;k++)tmp[k]=p[(o+k)%L];
      if(rev)for(int k=0;k<L;k++)p[k]=tmp[L-1-k];else memcpy(p,tmp,L*sizeof(int));
      int t=1+rnd()%tm;if(t>L-2)t=L-2;if(t<1)continue;
      int m=L-t;fsx=fsy=fsz=0;
      for(int k=0;k+1<m;k++){fsx+=st(cx[p[k]],cx[p[k+1]],DX);fsy+=st(cy[p[k]],cy[p[k+1]],DY);fsz+=st(cz[p[k]],cz[p[k+1]],DZ);}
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
  printf("dims 7x%dx%d cyc=%d R=%d bestL=%d score=%d moves=%ld curL=%d\n",DY,DZ,cyc,R,best,cyc?R*best-1:best,moves,L);
  return 0;
}
