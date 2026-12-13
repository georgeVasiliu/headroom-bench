#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#define NX 7
#define NY 8
#define NZ 9
#define N (NX*NY*NZ)

static int nbrs[N][6];
static int pathv[N], inpath[N], cnt[N], isfree[N];
static int bestv[N], bestlen=0;
static int freecnt;
static double tstart,tlimit;
static unsigned long long rngstate=88172645463325252ULL;
static int stopflag=0;
static long long iters=0, grows=0;

static inline unsigned long long rnd(void){ rngstate^=rngstate<<13; rngstate^=rngstate>>7; rngstate^=rngstate<<17; return rngstate; }
static double now(void){ struct timespec ts; clock_gettime(CLOCK_MONOTONIC,&ts); return ts.tv_sec+1e-9*ts.tv_nsec; }

static void savebest(void){
  FILE*f=fopen("/work/best.txt","w");
  for(int i=0;i<bestlen;i++){
    int id=bestv[i]; int z=id%NZ; int t=id/NZ; int y=t%NY; int x=t/NY;
    fprintf(f,"%d %d %d\n",x,y,z);
  }
  fclose(f);
}
static inline void push(int v,int len){
  pathv[len]=v; inpath[v]=len;
  if(isfree[v]){isfree[v]=0;freecnt--;}
  for(int k=0;k<6;k++){int w=nbrs[v][k]; if(inpath[w]<0){ if(cnt[w]==0){isfree[w]=0;freecnt--;} cnt[w]++; }}
}
static inline void pop(int v){
  for(int k=0;k<6;k++){int w=nbrs[v][k]; if(inpath[w]<0){ cnt[w]--; if(cnt[w]==0){isfree[w]=1;freecnt++;} }}
  if(cnt[v]==0){isfree[v]=1;freecnt++;}
  inpath[v]=-1;
}
static void initgraph(void){
  for(int x=0;x<NX;x++)for(int y=0;y<NY;y++)for(int z=0;z<NZ;z++){
    int id=((x*NY)+y)*NZ+z; int c=0;
    int xs[2]={(x+1)%NX,(x+NX-1)%NX};
    int ys[2]={(y+1)%NY,(y+NY-1)%NY};
    int zs[2]={(z+1)%NZ,(z+NZ-1)%NZ};
    for(int i=0;i<2;i++){ nbrs[id][c++]=((xs[i]*NY)+y)*NZ+z; }
    for(int i=0;i<2;i++){ nbrs[id][c++]=((x*NY)+ys[i])*NZ+z; }
    for(int i=0;i<2;i++){ nbrs[id][c++]=((x*NY)+y)*NZ+zs[i]; }
  }
}
static void resetstate(void){
  for(int i=0;i<N;i++){inpath[i]=-1;cnt[i]=0;isfree[i]=1;}
  freecnt=N;
}
/* grow from current head with randomized randomized greedy; returns length */
static int grow(int len,int mode){
  for(;;){
    int h=pathv[len-1]; int cand[6],key[6],nc=0;
    for(int k=0;k<6;k++){int w=nbrs[h][k]; if(inpath[w]<0&&cnt[w]==1){cand[nc]=w;
        int t=0; for(int q=0;q<6;q++){int u=nbrs[w][q]; if(inpath[u]<0&&cnt[u]==0)t++;}
        key[nc]=t; nc++;}}
    if(nc==0) return len;
    int bi;
    if(mode==0){ /* best key */
      bi=0; for(int i=1;i<nc;i++) if(key[i]>key[bi]) bi=i;
    } else if(mode==1){ /* random */
      bi=(int)(rnd()%(unsigned)nc);
    } else { /* weighted random among max-ish */
      int bk=-1; for(int i=0;i<nc;i++) if(key[i]>bk) bk=key[i];
      int idx[6],m=0; for(int i=0;i<nc;i++) if(key[i]>=bk-1) idx[m++]=i;
      bi=idx[rnd()%(unsigned)m];
    }
    push(cand[bi],len); len++;
    grows++;
  }
}
int main(int argc,char**argv){
  double tl = argc>1?atof(argv[1]):5.0;
  if(argc>2) rngstate = strtoull(argv[2],0,10)*2654435761ULL+88172645463325252ULL;
  initgraph();
  tstart=now(); tlimit=tl;
  /* random greedy initial */
  while(!stopflag && now()-tstart<tlimit*0.15){
    resetstate();
    push((int)(rnd()%N),0);
    int len=grow(1,2);
    if(len>bestlen){bestlen=len;memcpy(bestv,pathv,sizeof(int)*len);savebest();}
    for(int i=len-1;i>=0;i--) pop(pathv[i]);
  }
  /* ILS */
  int curlen=bestlen;
  memcpy(pathv,bestv,sizeof(int)*bestlen);
  resetstate(); for(int i=0;i<curlen;i++) push(bestv[i],i);
  int curbuf[N];
  while(!stopflag && now()-tstart<tlimit){
    if((iters&255)==0 && now()-tstart>tlimit) break;
    iters++;
    if(curlen>bestlen){bestlen=curlen;memcpy(bestv,pathv,sizeof(int)*curlen);savebest();}
    int t=1+(int)(rnd()%6);
    if(t>=curlen) t=curlen-1;
    memcpy(curbuf,pathv,sizeof(int)*curlen);
    for(int i=0;i<t;i++) pop(pathv[curlen-1-i]);
    int newcom=curlen-t;
    int mode = (rnd()%8==0)?1:2;
    int newlen=grow(newcom,mode);
    if(newlen>bestlen){bestlen=newlen;memcpy(bestv,pathv,sizeof(int)*newlen);savebest();}
    if(newlen>=curlen){
      curlen=newlen;
    } else if(newlen>=curlen-1 && (rnd()%2)==0){
      curlen=newlen;
    } else {
      /* restore */
      for(int i=newlen-1;i>=newcom;i--) pop(pathv[i]);
      for(int i=0;i<t;i++) push(curbuf[curlen-1-i],curlen-t+i);
    }
    /* occasional restart from best prefix */
    if((iters%200000)==0){
      for(int i=curlen-1;i>=0;i--) pop(pathv[i]);
      curlen=bestlen; memcpy(pathv,bestv,sizeof(int)*bestlen);
      for(int i=0;i<curlen;i++) push(bestv[i],i);
    }
  }
  fprintf(stderr,"best=%d iters=%lld grows=%lld\n",bestlen,iters,grows);
  printf("%d\n",bestlen);
  return 0;
}
