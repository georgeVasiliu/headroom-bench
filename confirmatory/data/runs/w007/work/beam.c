#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#define N 504
#define DX 7
#define DY 8
#define DZ 9
#define MAXW 4000
static int nbr[N][6];
typedef struct { unsigned short len; unsigned short path[N]; unsigned char cnt[N]; unsigned char used[(N+7)/8]; } State;
static State *cur,*nxt;
static int best,bestpath[N];
static double t0,tl; static int mode;
static unsigned long long rs;
static inline unsigned long long rnd(){rs^=rs<<13;rs^=rs>>7;rs^=rs<<17;return rs;}
static inline int idx(int x,int y,int z){return x+DX*(y+DY*z);}
static void save(void){FILE*f=fopen("/work/best.txt","w");for(int i=0;i<best;i++){int v=bestpath[i];fprintf(f,"%d %d %d\n",v%DX,(v/DX)%DY,v/(DX*DY));}fclose(f);}
static void build(void){for(int z=0;z<DZ;z++)for(int y=0;y<DY;y++)for(int x=0;x<DX;x++){int v=idx(x,y,z),k=0;
nbr[v][k++]=idx((x+1)%DX,y,z);nbr[v][k++]=idx((x+DX-1)%DX,y,z);nbr[v][k++]=idx(x,(y+1)%DY,z);nbr[v][k++]=idx(x,(y+DY-1)%DY,z);nbr[v][k++]=idx(x,y,(z+1)%DZ);nbr[v][k++]=idx(x,y,(z+DZ-1)%DZ);}}
static inline int isused(State*s,int v){return (s->used[v>>3]>>(v&7))&1;}
static inline void setused(State*s,int v,int val){ if(val) s->used[v>>3]|=(1<<(v&7)); else s->used[v>>3]&=~(1<<(v&7)); }
static int scoretab[64];
static int score(State*s,int sc){
  int u=s->path[s->len-1]; int lm=0,tot=0;
  for(int k=0;k<6;k++){int w=nbr[u][k]; if(!isused(s,w)){ tot++; if(s->cnt[w]==1) lm++; }}
  if(mode==0) return lm*8+tot;
  if(mode==1) return (5-lm)*8+tot;
  if(mode==2) return lm*8+ (int)(rnd()&7);
  return lm*8+tot + (int)(rnd()%3);
}
static int cmp(const void*a,const void*b){ const int *x=a,*y=b; return y[1]-x[1]; }
int main(int argc,char**argv){
  int W=argc>1?atoi(argv[1]):500; tl=argc>2?atof(argv[2]):10; mode=argc>3?atoi(argv[3]):0;
  rs=argc>4?atoll(argv[4])*2654435761ULL+999ULL:12345ULL;
  build();
  int capW=W>N?W:N; cur=malloc(sizeof(State)*(size_t)capW); nxt=malloc(sizeof(State)*(size_t)capW*8);
  static int sc[8*MAXW]; static int sidx[8*MAXW];
  t0=clock(); best=0;
  int ncur=0;
  for(int v=0;v<N;v++){ State*s=&cur[ncur++]; s->len=1; s->path[0]=v; memset(s->cnt,0,N); memset(s->used,0,(N+7)/8); setused(s,v,1); for(int k=0;k<6;k++)s->cnt[nbr[v][k]]++; }
  int level=1;
  while(ncur>0){
    int nc=0;
    for(int i=0;i<ncur;i++){
      State*s=&cur[i];
      int base=s->path[s->len-1], rev=0;
      int cand[6],cn=0;
      for(int k=0;k<6;k++){int w=nbr[base][k]; if(!isused(s,w)&&s->cnt[w]==1)cand[cn++]=w;}
      if(cn==0){ base=s->path[0]; rev=1;
        for(int k=0;k<6;k++){int w=nbr[base][k]; if(!isused(s,w)&&s->cnt[w]==1)cand[cn++]=w;}
      }
      for(int j=0;j<cn;j++){
        State*c=&nxt[nc]; memcpy(c,s,sizeof(State));
        if(rev){ for(int a=0,b=c->len-1;a<b;a++,b--){unsigned short t=c->path[a];c->path[a]=c->path[b];c->path[b]=t;} }
        int w=cand[j];
        c->path[c->len++]=w; setused(c,w,1);
        for(int k=0;k<6;k++){int z=nbr[w][k]; if(!isused(c,z)) c->cnt[z]++;}
        sc[nc]=score(c,0); sidx[nc]=nc; nc++;
      }
    }
    if(nc==0) break;
    static int pairbuf[8*MAXW][2];
    for(int i=0;i<nc;i++){pairbuf[i][0]=i;pairbuf[i][1]=sc[i];}
    qsort(pairbuf,nc,sizeof(pairbuf[0]),cmp);
    int keep=nc<W?nc:W;
    for(int i=0;i<keep;i++){ memcpy(&cur[i],&nxt[pairbuf[i][0]],sizeof(State)); }
    /* careful: overwrite cur while reading nxt -> cur and nxt are different buffers, ok */
    ncur=keep; level++;
    if(cur[0].len>best){ best=cur[0].len; memcpy(bestpath,cur[0].path,sizeof(int)*best); save(); }
    if((double)(clock()-t0)/CLOCKS_PER_SEC>tl) break;
  }
  printf("W=%d mode=%d best=%d level=%d\n",W,mode,best,level);
  return 0;
}
