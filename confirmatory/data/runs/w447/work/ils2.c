#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#define N 504
static int adj[N][6];
static int inpath[N], cnt[N];
static int path[N], best_path[N], best_m;
static int cur_path[N], cur_m;
static unsigned long long rs = 88172645463325252ULL;
static inline unsigned long long rnd(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static int m;

static void revpath(void){ for(int i=0,j=m-1;i<j;i++,j--){int t=path[i];path[i]=path[j];path[j]=t;} }

static int ncand(int head,int*cl){
  int nc=0;
  for(int k=0;k<6;k++){ int w=adj[head][k]; if(!inpath[w]&&cnt[w]==1) cl[nc++]=w; }
  return nc;
}
/* onward degree: valid candidates after adding w (excluding head) */
static int onward(int w){
  int dg=0;
  for(int k=0;k<6;k++){ int u=adj[w][k]; if(!inpath[u]&&cnt[u]==0) dg++; }
  return dg;
}
static void addv(int w){ path[m++]=w; inpath[w]=1; for(int k=0;k<6;k++) cnt[adj[w][k]]++; }
static void remv(void){ m--; int v=path[m]; inpath[v]=0; for(int k=0;k<6;k++) cnt[adj[v][k]]--; }

/* grow until both ends stuck. randpct: prob of random choice. mode:0 min-degree,1 max-degree,2 lookahead */
static int grow(int randpct,int mode){
  int since_flip=1;
  for(;;){
    int head=path[m-1];
    int cl[6]; int nc=ncand(head,cl);
    if(!nc){
      if(since_flip){ revpath(); since_flip=0; continue; }
      return m;
    }
    int pick;
    if(nc>1 && (int)(rnd()%100)<randpct){ pick=cl[rnd()%nc]; }
    else if(mode==2 && nc>1){
      /* lookahead: for each candidate, simulate one more step, count onward options */
      int bestscore=-1;
      int cand[6];
      for(int i=0;i<nc;i++){
        int w=cl[i];
        addv(w);
        int cl2[6]; int nc2=ncand(path[m-1],cl2);
        int sc=nc2*100;
        if(nc2>0){ int bd=99; for(int j=0;j<nc2;j++){int d=onward(cl2[j]); if(d<bd)bd=d;} sc-=bd; }
        remv();
        if(sc>bestscore){bestscore=sc; cand[0]=w; cand[1]=1;} else if(sc==bestscore){cand[cand[1]++]=w;}
      }
      pick=cand[rnd()%cand[1]];
    } else {
      int key[6];
      for(int i=0;i<nc;i++) key[i]=onward(cl[i]);
      int bestk=key[0];
      for(int i=1;i<nc;i++){ if(mode==0? key[i]<bestk : key[i]>bestk) bestk=key[i]; }
      int cntt=0;
      for(int i=0;i<nc;i++) if(key[i]==bestk) cntt++;
      int r=rnd()%cntt, bi=0;
      for(int i=0;i<nc;i++) if(key[i]==bestk){ if(r==0){bi=i;break;} r--; }
      pick=cl[bi];
    }
    addv(pick); since_flip=1;
  }
}

static void save(const char*fn){
  FILE*f=fopen(fn,"w");
  for(int i=0;i<best_m;i++){ int v=best_path[i]; fprintf(f,"%d %d %d\n",v%7,(v/7)%8,v/56); }
  fclose(f);
}

int main(int argc,char**argv){
  unsigned long long seed=argc>1?strtoull(argv[1],0,10):12345;
  double tl=argc>2?atof(argv[2]):10.0;
  int randpct=argc>3?atoi(argv[3]):20;
  int mode=argc>4?atoi(argv[4]):0;
  int accw=argc>5?atoi(argv[5]):0;
  int restartpct=argc>6?atoi(argv[6]):1;
  const char*out=argc>7?argv[7]:"best.txt";
  for(int z=0;z<9;z++)for(int y=0;y<8;y++)for(int x=0;x<7;x++){
    int i=x+7*(y+8*z), c=0;
    adj[i][c++]=(x+1)%7+7*(y+8*z);
    adj[i][c++]=(x+6)%7+7*(y+8*z);
    adj[i][c++]=x+7*((y+1)%8+8*z);
    adj[i][c++]=x+7*((y+7)%8+8*z);
    adj[i][c++]=x+7*(y+8*((z+1)%9));
    adj[i][c++]=x+7*(y+8*((z+8)%9));
  }
  rs=seed*2654435761ULL+1234567ULL; if(!rs) rs=1;
  clock_t t0=clock();
  best_m=0; cur_m=0;
  long long iters=0;
  while(1){
    if(((iters&63)==0) && (double)(clock()-t0)/CLOCKS_PER_SEC > tl) break;
    iters++;
    int do_restart = (cur_m==0) || ((int)(rnd()%10000) < restartpct);
    if(do_restart){
      memset(inpath,0,sizeof(inpath)); memset(cnt,0,sizeof(cnt));
      int s=(int)(rnd()%N);
      path[0]=s; m=1; inpath[s]=1;
      for(int k=0;k<6;k++) cnt[adj[s][k]]++;
      m=grow(randpct,mode);
    } else {
      memset(inpath,0,sizeof(inpath)); memset(cnt,0,sizeof(cnt));
      m=cur_m; memcpy(path,cur_path,sizeof(int)*m);
      for(int i=0;i<m;i++){ inpath[path[i]]=1; for(int k=0;k<6;k++) cnt[adj[path[i]][k]]++; }
      int cut; unsigned long long r=rnd()%100;
      if(r<40) cut=1+(int)(rnd()%(unsigned)m);
      else if(r<80) cut = m - (int)(rnd()%(unsigned)(m/2+1));
      else cut = m - (int)(rnd()%12);
      if(cut<1) cut=1; if(cut>m) cut=m;
      while(m>cut) remv();
      m=grow(randpct,mode);
    }
    if(m>=cur_m-accw){ cur_m=m; memcpy(cur_path,path,sizeof(int)*m); }
    if(m>best_m){ best_m=m; memcpy(best_path,path,sizeof(int)*m); save(out); }
  }
  printf("best %d iters %lld\n",best_m,iters);
  save(out);
  return 0;
}
