#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#define N 504
static int adj[N][6];
static int inpath[N], cnt[N];
static int path[N], best_path[N], best_m, m;
static int oldmid[N], nold;
static int bpiece[N], nb;
static int midbest[N], nmidbest, mid_best_total;
static int mid_budget;
static unsigned long long rs = 88172645463325252ULL;
static inline unsigned long long rnd(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static int randpct=15, dfsbudget=300;

static inline int adjac(int a,int b){ for(int k=0;k<6;k++) if(adj[a][k]==b) return 1; return 0; }
static void revpath(void){ for(int i=0,j=m-1;i<j;i++,j--){int t=path[i];path[i]=path[j];path[j]=t;} }
static void addv(int w){ path[m++]=w; inpath[w]=1; for(int k=0;k<6;k++) cnt[adj[w][k]]++; }
static void remv(void){ m--; int v=path[m]; inpath[v]=0; for(int k=0;k<6;k++) cnt[adj[v][k]]--; }

static int ncand(int head,int*cl){
  int nc=0;
  for(int k=0;k<6;k++){ int w=adj[head][k]; if(!inpath[w]&&cnt[w]==1) cl[nc++]=w; }
  return nc;
}
static int onward(int w){
  int dg=0;
  for(int k=0;k<6;k++){ int u=adj[w][k]; if(!inpath[u]&&cnt[u]==0) dg++; }
  return dg;
}
static int grow(int rp){
  int since_flip=1;
  for(;;){
    int head=path[m-1];
    int cl[6]; int nc=ncand(head,cl);
    if(!nc){ if(since_flip){ revpath(); since_flip=0; continue;} return m; }
    int pick;
    if(nc>1 && (int)(rnd()%100)<rp) pick=cl[rnd()%nc];
    else {
      int key[6];
      for(int i=0;i<nc;i++) key[i]=onward(cl[i]);
      int bk=key[0];
      for(int i=1;i<nc;i++) if(key[i]<bk) bk=key[i];
      int c=0; for(int i=0;i<nc;i++) if(key[i]==bk) c++;
      int r=rnd()%c, bi=0;
      for(int i=0;i<nc;i++) if(key[i]==bk){ if(r==0){bi=i;break;} r--; }
      pick=cl[bi];
    }
    addv(pick); since_flip=1;
  }
}

/* DFS for the destroyed middle segment. path[0..i] = A prefix (m = i+1 at entry).
   B piece is in inpath/cnt but not in path. Closure when head adjacent to bpiece[0]. */
static void mdfs(void){
  if(--mid_budget < 0) return;
  int head=path[m-1];
  /* closure candidates: w not in path, adjacent to head, cnt[w]==2 (head + bpiece[0]) */
  for(int k=0;k<6;k++){
    int w=adj[head][k];
    if(inpath[w]||cnt[w]!=2) continue;
    if(!adjac(w,bpiece[0])) continue;
    int tot = m + 1 + nb;
    if(tot > mid_best_total){
      mid_best_total = tot; nmidbest = m;
      memcpy(midbest, path, sizeof(int)*m);
      midbest[nmidbest++] = w;
    }
  }
  int cl[6],key[6],nc=0;
  for(int k=0;k<6;k++){ int w=adj[head][k]; if(!inpath[w]&&cnt[w]==1) cl[nc++]=w; }
  if(!nc) return;
  for(int i=0;i<nc;i++) key[i]=onward(cl[i]);
  for(int i=nc-1;i>0;i--){ int j=(int)(rnd()%(unsigned)(i+1)); int t=cl[i];cl[i]=cl[j];cl[j]=t; t=key[i];key[i]=key[j];key[j]=t; }
  for(int i=1;i<nc;i++){ int c=cl[i],kk=key[i],j=i-1; while(j>=0&&key[j]>kk){cl[j+1]=cl[j];key[j+1]=key[j];j--;} cl[j+1]=c;key[j+1]=kk; }
  for(int i=0;i<nc;i++){
    addv(cl[i]);
    mdfs();
    remv();
    if(mid_budget<0) return;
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
  dfsbudget=argc>3?atoi(argv[3]):300;
  randpct=argc>4?atoi(argv[4]):15;
  const char*out=argc>5?argv[5]:"best.txt";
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
  best_m=0; m=0;
  long long iters=0, acc=0;
  while(1){
    if(((iters&63)==0) && (double)(clock()-t0)/CLOCKS_PER_SEC > tl) break;
    iters++;
    if(m==0){
      memset(inpath,0,sizeof(inpath)); memset(cnt,0,sizeof(cnt));
      int s=(int)(rnd()%N); addv(s);
      grow(randpct);
      if(m>best_m){best_m=m;memcpy(best_path,path,sizeof(int)*m);save(out);}
      continue;
    }
    if((int)(rnd()%2000)==0){
      if((int)(rnd()%2)){ m=0; continue; }
      /* restore best */
      m=0; memset(inpath,0,sizeof(inpath)); memset(cnt,0,sizeof(cnt));
      for(int t=0;t<best_m;t++) addv(best_path[t]);
      continue;
    }
    int mtot=m;
    if(mtot<6) { m=0; continue; }
    if((int)(rnd()%2)) revpath();
    /* choose middle length L */
    unsigned long long r=rnd()%100; int L;
    if(r<50) L=1+(int)(rnd()%10);
    else if(r<80) L=1+(int)(rnd()%(unsigned)(mtot/4+1));
    else L=1+(int)(rnd()%(unsigned)(mtot/2+1));
    if(L>mtot-3) L=mtot-3;
    if(L<1) L=1;
    int maxi=mtot-L-2; if(maxi<0) { m=0; continue; }
    int i=(int)(rnd()%(unsigned)(maxi+1));
    int j=i+L+1;
    /* save pieces */
    nold=0; for(int t=i+1;t<j;t++) oldmid[nold++]=path[t];
    nb=0; for(int t=j;t<mtot;t++) bpiece[nb++]=path[t];
    int Alen=i+1;
    /* truncate to A */
    while(m>Alen) remv();
    /* add B into inpath/cnt */
    for(int t=0;t<nb;t++){ int b=bpiece[t]; inpath[b]=1; for(int k=0;k<6;k++) cnt[adj[b][k]]++; }
    mid_best_total=0; nmidbest=0; mid_budget=dfsbudget;
    mdfs();
    /* remove B from inpath/cnt */
    for(int t=0;t<nb;t++){ int b=bpiece[t]; inpath[b]=0; for(int k=0;k<6;k++) cnt[adj[b][k]]--; }
    if(mid_best_total>0 && mid_best_total>=mtot){
      /* build new path: midbest holds A+middle; then append B */
      for(int t=Alen;t<nmidbest;t++) addv(midbest[t]);
      for(int t=0;t<nb;t++){ int b=bpiece[t]; addv(b); }
      acc++;
      grow(randpct);
      if(m>best_m){best_m=m;memcpy(best_path,path,sizeof(int)*m);save(out);}
    } else {
      for(int t=0;t<nold;t++) addv(oldmid[t]);
    }
  }
  printf("best %d iters %lld acc %lld\n",best_m,iters,acc);
  save(out);
  return 0;
}
