#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <time.h>
#define N 504
#define W 8
static int IDX[64][64][64]; static int DA=7,DB=8,DC=9; static int GN=504; static int NDIR=6; static int CX[N],CY[N],CZ[N];
static int NBL[N][6]; static uint64_t NM[N][W];
static double now(void){struct timespec t;clock_gettime(CLOCK_MONOTONIC,&t);return t.tv_sec+1e-9*t.tv_nsec;}
static uint64_t rngs=88172645463325252ULL;
static inline uint64_t rnd(){rngs^=rngs<<13;rngs^=rngs>>7;rngs^=rngs<<17;return rngs;}
static inline int rndn(int n){return (int)(rnd()% (uint64_t)n);}
static int bestlen=0,bestpath[N];
static void save(void){char nm[64];sprintf(nm,"/work/sol_%d.txt",bestlen);FILE*f=fopen(nm,"w");for(int i=0;i<bestlen;i++)fprintf(f,"%d %d %d\n",CX[bestpath[i]],CY[bestpath[i]],CZ[bestpath[i]]);fclose(f);}
typedef struct { uint16_t path[N]; uint64_t S[W]; uint8_t cnt[N]; uint16_t len; uint16_t nfree, none; int score; } St;
#define MAXB 3000
static St *beamA,*beamB,*cur,*best,*tmpst;
typedef struct { int score; int parent; int u; } Ch;
static Ch *ch;
static int wc=0, noise=0, wn=16;
static inline int isin(St*s,int v){return (s->S[v>>6]>>(v&63))&1;}
static void build_state(St*s,int*path,int len){
  memset(s,0,sizeof(St)); s->len=len;
  for(int i=0;i<len;i++){s->path[i]=path[i]; s->S[path[i]>>6]|=1ULL<<(path[i]&63);}
  for(int i=0;i<len;i++) for(int j=0;j<NDIR;j++) s->cnt[NBL[path[i]][j]]++;
  int nf=0,no=0;
  for(int v=0;v<GN;v++) if(!isin(s,v)){ if(s->cnt[v]==0)nf++; else if(s->cnt[v]==1)no++; }
  s->nfree=nf; s->none=no;
}
/* beam search from a given state; returns best length found, path in out */
static int beamsearch(St*init,int B,int*out,int tlim_flag,double dead){
  St*a=beamA,*b=beamB; memcpy(a,init,sizeof(St)); int nb=1, bl=0;
  while(nb>0){
    int nc=0;
    for(int i=0;i<nb;i++){
      St*s=&a[i]; int tail=s->path[s->len-1]; int buf[6],c=0;
      for(int j=0;j<NDIR;j++){int u=NBL[tail][j]; if(!isin(s,u)&&s->cnt[u]==1) buf[c++]=u;}
      if(c==0){
        for(int p=0,q=s->len-1;p<q;p++,q--){uint16_t t=s->path[p];s->path[p]=s->path[q];s->path[q]=t;}
        tail=s->path[s->len-1]; c=0;
        for(int j=0;j<NDIR;j++){int u=NBL[tail][j]; if(!isin(s,u)&&s->cnt[u]==1) buf[c++]=u;}
        if(c==0){
          if(s->len>bl){bl=s->len;for(int k2=0;k2<s->len;k2++)out[k2]=s->path[k2];}
          continue;
        }
      }
      for(int j=0;j<c;j++){
        int u=buf[j]; int nf=s->nfree;
        for(int k2=0;k2<NDIR;k2++){int w=NBL[u][k2]; if(!isin(s,w)&&s->cnt[w]==0) nf--;}
        int sc=wn*nf+wc*c + (noise? (int)(rnd()%(uint64_t)noise):0);
        Ch*cc=&ch[nc++]; cc->score=sc; cc->parent=i; cc->u=u;
      }
    }
    if(nc==0) break;
    if(nc>B){
      int lo=0,hi=nc-1,target=B-1;
      while(lo<hi){
        int p=ch[lo+rndn(hi-lo+1)].score; int i=lo,j=hi;
        while(i<=j){ while(ch[i].score>p)i++; while(ch[j].score<p)j--; if(i<=j){Ch t=ch[i];ch[i]=ch[j];ch[j]=t;i++;j--;} }
        if(target<=j)hi=j; else if(target>=i)lo=i; else break;
      }
      nc=B;
    }
    for(int i=0;i<nc;i++){
      St*s=&a[ch[i].parent]; St*d=&b[i]; memcpy(d,s,sizeof(St)); int u=ch[i].u;
      for(int k2=0;k2<NDIR;k2++){int w=NBL[u][k2]; if(!isin(s,w)&&s->cnt[w]==0) d->nfree--; d->cnt[w]++;}
      d->cnt[u]=1; d->path[d->len]=u; d->len++; d->S[u>>6]|=1ULL<<(u&63);
    }
    St*t=a;a=b;b=t; nb=nc;
  }
  return bl;
}
/* insertion closure on a path */
static int pos_[N];
static int insert_closure(int*path,int len){
  uint64_t S[W]; memset(S,0,sizeof(S));
  for(int i=0;i<len;i++){S[path[i]>>6]|=1ULL<<(path[i]&63); pos_[path[i]]=i;}
  int improved=1;
  while(improved){
    improved=0;
    int ord[N],cnt2=0;
    for(int v=0;v<GN;v++) if(!(S[v>>6]>>(v&63)&1)) ord[cnt2++]=v;
    for(int i=cnt2-1;i>0;i--){int j=rndn(i+1);int t=ord[i];ord[i]=ord[j];ord[j]=t;}
    for(int oi=0;oi<cnt2;oi++){
      int u=ord[oi]; int a=-1,bb=-1,k=0;
      for(int w=0;w<W;w++){uint64_t x=NM[u][w]&S[w];
        while(x){int bit=__builtin_ctzll(x);x&=x-1;int nb2=(w<<6)+bit;if(k==0)a=nb2;else bb=nb2;k++;if(k>2)break;}
        if(k>2)break;}
      if(k!=2)continue;
      int pa=pos_[a],pb=pos_[bb]; if(pa>pb){int t=pa;pa=pb;pb=t;}
      if(pb!=pa+1)continue;
      for(int i=len;i>pb;i--){path[i]=path[i-1];pos_[path[i]]=i;}
      path[pb]=u;pos_[u]=pb;len++;S[u>>6]|=1ULL<<(u&63);improved=1;
      break;
    }
  }
  return len;
}
int main(int argc,char**argv){
  double tl=argc>1?atof(argv[1]):10.0; int B=argc>2?atoi(argv[2]):1000;
  wc=argc>3?atoi(argv[3]):0; noise=argc>4?atoi(argv[4]):0; wn=argc>8?atoi(argv[8]):16;
  int useils=argc>5?atoi(argv[5]):1; int B2=argc>6?atoi(argv[6]):150;
  if(argc>7) rngs=strtoull(argv[7],0,10)*2654435761ULL+12345;
  if(B>MAXB)B=MAXB; if(B2>MAXB)B2=MAXB;
  if(argc>11){DA=atoi(argv[9]);DB=atoi(argv[10]);DC=atoi(argv[11]);}
  int n=0;NDIR=(DA==1)?4:6;GN=DA*DB*DC;
  for(int x=0;x<DA;x++)for(int y=0;y<DB;y++)for(int z=0;z<DC;z++){IDX[x][y][z]=n;CX[n]=x;CY[n]=y;CZ[n]=z;n++;}
  for(int x=0;x<DA;x++)for(int y=0;y<DB;y++)for(int z=0;z<DC;z++){
    int v=IDX[x][y][z],k=0;
    int nb[6][3]={{((x+1)%DA),y,z},{((x+DA-1)%DA),y,z},{x,(y+1)%DB,z},{x,(y+DB-1)%DB,z},{x,y,(z+1)%DC},{x,y,(z+DC-1)%DC}};
    for(int i=0;i<6;i++){ if(DA==1&&i<2) continue; int u=IDX[nb[i][0]][nb[i][1]][nb[i][2]];NBL[v][k++]=u;NM[v][u>>6]|=1ULL<<(u&63);}
  }
  beamA=malloc(sizeof(St)*MAXB); beamB=malloc(sizeof(St)*MAXB);
  ch=malloc(sizeof(Ch)*MAXB*6); cur=malloc(sizeof(St)); best=malloc(sizeof(St)); tmpst=malloc(sizeof(St));
  double t0=now(),dead=t0+tl; int runs=0;
  int out[N];
  while(now()<dead){
    runs++;
    int s0=rndn(n);
    build_state(cur,&s0,1);
    int L=beamsearch(cur,B,out,0,dead);
    if(L>0){ L=insert_closure(out,L);
      if(L>bestlen){bestlen=L;memcpy(bestpath,out,L*sizeof(int));save();fprintf(stderr,"%d %.2f r%d\n",bestlen,now()-t0,runs);} }
    if(!useils) continue;
    /* ILS on best */
    int fail=0;
    while(fail<40 && now()<dead){
      memcpy(out,bestpath,bestlen*sizeof(int));
      int k;
      if(rnd()%3==0) k=rndn(bestlen+1); else {k=bestlen-1-(int)(rnd()%6); if(k<0)k=0;}
      build_state(cur,out,k);
      int L2=beamsearch(cur,B2,out,0,dead);
      L2=insert_closure(out,L2);
      if(L2>=bestlen){ if(L2>bestlen){bestlen=L2;memcpy(bestpath,out,L2*sizeof(int));save();fprintf(stderr,"%d %.2f ILS\n",bestlen,now()-t0);} fail=0; }
      else fail++;
    }
  }
  printf("best %d runs %d\n",bestlen,runs);
  return 0;
}
