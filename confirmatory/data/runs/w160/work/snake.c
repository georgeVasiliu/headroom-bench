#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#define NV 504
static int nb[NV][6];
static int p[NV], pos[NV], m;
static int best, bp[NV];
static unsigned long long rs;
static double tlim; static time_t t0;
static inline unsigned rnd(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return (unsigned)(rs>>11); }
static int timedout(void){ return difftime(time(0),t0) >= tlim; }
static int idx(int x,int y,int z){ return x*72+y*9+z; }

static void build(void){
  int x,y,z;
  for(x=0;x<7;x++)for(y=0;y<8;y++)for(z=0;z<9;z++){
    int v=idx(x,y,z),k=0;
    nb[v][k++]=idx((x+1)%7,y,z); nb[v][k++]=idx((x+6)%7,y,z);
    nb[v][k++]=idx(x,(y+1)%8,z); nb[v][k++]=idx(x,(y+7)%8,z);
    nb[v][k++]=idx(x,y,(z+1)%9); nb[v][k++]=idx(x,y,(z+8)%9);
  }
}
static void savebest(void){
  FILE*f=fopen("/work/best.txt","w");
  int i;
  for(i=0;i<best;i++) fprintf(f,"%d %d %d\n", bp[i]/72, (bp[i]%72)/9, bp[i]%9);
  fclose(f);
}
static void record(void){ if(m>best){ best=m; memcpy(bp,p,sizeof(int)*m); savebest(); } }

static inline int pcount(int w,int t,int *jj){
  int k,c=0; *jj=-1;
  for(k=0;k<6;k++){ int u=nb[w][k]; int q=pos[u]; if(q>=0){ c++; if(u!=t) *jj=q; } }
  return c;
}

/* grow at active end p[m-1]; Warnsdorff-ish random choice */
static int grow(void){
  int t=p[m-1];
  int app[6], sc[6], apn=0, i, j;
  for(i=0;i<6;i++){
    int w=nb[t][i];
    if(pos[w]>=0) continue;
    if(pcount(w,t,&j)==1){
      /* count free neighbours of w (onward options) */
      int s=0,k;
      for(k=0;k<6;k++){ int u=nb[w][k]; if(pos[u]<0) s++; }
      app[apn]=w; sc[apn]=s; apn++;
    }
  }
  if(!apn) return 0;
  int w;
  if(apn==1) w=app[0];
  else {
    if(rnd()%4==0) w=app[rnd()%apn];
    else { int bq=0,bs=99; for(i=0;i<apn;i++) if(sc[i]<bs){bs=sc[i];bq=i;} w=app[bq]; }
  }
  p[m]=w; pos[w]=m; m++;
  return 1;
}

static int backbite(void){
  int t=p[m-1];
  int cand[6], cj[6], cn=0, i, j, k;
  for(i=0;i<6;i++){
    int w=nb[t][i];
    if(pos[w]>=0) continue;
    if(pcount(w,t,&j)==2){ cand[cn]=w; cj[cn]=j; cn++; }
  }
  if(!cn) return 0;
  int q=rnd()%cn, w=cand[q]; j=cj[q];
  int a=j+1,b=m-1;
  while(a<b){ int tmp=p[a]; p[a]=p[b]; p[b]=tmp; a++; b--; }
  for(k=m-1;k>=j+1;k--) p[k+1]=p[k];
  p[j+1]=w;
  pos[p[m]]=-1;
  for(k=j+1;k<m;k++) pos[p[k]]=k;
  return 1;
}

static void flip(void){
  int a=0,b=m-1;
  while(a<b){ int tmp=p[a]; p[a]=p[b]; p[b]=tmp; pos[p[a]]=a; pos[p[b]]=b; a++; b--; }
  if(a==b) pos[p[a]]=a;
}

static int validate(void){
  int i,k;
  for(i=0;i<m;i++) if(pos[p[i]]!=i) return 0;
  for(i=0;i<m;i++) for(k=0;k<6;k++){ int u=nb[p[i]][k]; int q=pos[u]; if(q>=0 && abs(q-i)!=1) return 0; }
  return 1;
}

int main(int argc,char**argv){
  long long steps = argc>1? atoll(argv[1]) : 3000;
  rs = argc>2? strtoull(argv[2],0,10) : 88172645463325252ULL;
  tlim = argc>3? atof(argv[3]) : 10.0;
  if(!rs) rs=1;
  t0=time(0);
  build();
  best=0;
  long long round=0;
  while(!timedout()){
    round++;
    memset(pos,-1,sizeof(pos));
    int keep=0;
    unsigned r=rnd()%100;
    if(best>8 && r<55){
      /* random window of best path */
      int len = 1 + (int)(rnd()% (unsigned)best);
      int st  = (int)(rnd()% (unsigned)(best-len+1));
      keep = len;
      memcpy(p, bp+st, sizeof(int)*keep);
      for(int i=0;i<keep;i++) pos[p[i]]=i;
    } else if(best>8 && r<85){
      int len = best - (int)(rnd()% (unsigned)(1+best/8));
      if(len<1) len=1;
      keep=len; memcpy(p,bp,sizeof(int)*keep);
      for(int i=0;i<keep;i++) pos[p[i]]=i;
    } else {
      int v=rnd()%NV; p[0]=v; pos[v]=0; keep=1;
    }
    m=keep;
    record();
    for(int g=0;g<3;g++){ while(grow()) record(); if(g<2) flip(); }
    for(long long it=0; it<steps; it++){
      if(grow()){ record(); continue; }
      int rr=rnd()%4;
      if(rr==0) flip();
      else if(rr==1){ flip(); backbite(); }
      else if(!backbite()) flip();
      if((it&2047)==0 && timedout()) break;
    }
    if(!validate()){ printf("BUG m=%d\n",m); return 1; }
  }
  savebest();
  printf("best %d rounds %lld\n",best,round);
  return 0;
}
