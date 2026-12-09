#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#define N 47
#define NC (N*N)
#define MAXP 40000

static int np=0;
static int pc[MAXP][7];
static int cs_off[NC+1];
static int *cs_list; /* size 7*MAXP */

static int base[7][2]={{0,0},{0,1},{0,2},{0,3},{1,1},{2,0},{2,1}};

static int cmp7(const void*a,const void*b){
  const int *x=a,*y=b;
  for(int i=0;i<7;i++) if(x[i]!=y[i]) return x[i]-y[i];
  return 0;
}

/* shapes */
static int shapes[8][7][2];
static int ns=0;

static void normshape(int s[7][2]){
  int mx=1000,my=1000;
  for(int i=0;i<7;i++){ if(s[i][0]<mx)mx=s[i][0]; if(s[i][1]<my)my=s[i][1];}
  for(int i=0;i<7;i++){ s[i][0]-=mx; s[i][1]-=my; }
  /* sort */
  for(int i=0;i<7;i++)for(int j=i+1;j<7;j++){
    if(s[j][0]<s[i][0]||(s[j][0]==s[i][0]&&s[j][1]<s[i][1])){
      int t0=s[i][0],t1=s[i][1]; s[i][0]=s[j][0]; s[i][1]=s[j][1]; s[j][0]=t0; s[j][1]=t1;
    }
  }
}
static int same(int a[7][2],int b[7][2]){
  for(int i=0;i<7;i++) if(a[i][0]!=b[i][0]||a[i][1]!=b[i][1]) return 0;
  return 1;
}
static void addshape(int s[7][2]){
  int t[7][2];
  memcpy(t,s,sizeof(t)); normshape(t);
  for(int i=0;i<ns;i++) if(same(shapes[i],t)) return;
  memcpy(shapes[ns],t,sizeof(t)); ns++;
}

static void genshapes(void){
  int cur[7][2], refl[7][2];
  memcpy(cur,base,sizeof(cur));
  for(int r=0;r<4;r++){
    int nx[7][2];
    for(int i=0;i<7;i++){ nx[i][0]=cur[i][1]; nx[i][1]=-cur[i][0]; }
    memcpy(cur,nx,sizeof(cur));
    addshape(cur);
    for(int i=0;i<7;i++){ refl[i][0]=-cur[i][0]; refl[i][1]=cur[i][1]; }
    addshape(refl);
  }
}

static int occ[NC];
static int hole[NC];
static int blocked[MAXP];
static int freeCnt[NC];

static int target;
static int best=0;
static int bestpcs[400][7];
static int solutionFound=0;
static int curpcs[400][7];
static int curcount=0;
static long long nodes=0;
static long long nodelimit=0;
static int rngstate=12345;
static int rnd(void){ rngstate = rngstate*1103515245 + 12345; return (rngstate>>8)&0x7fffffff; }

static int order[MAXP]; /* random tie-break order of placements */
static int orank[MAXP];

static void place_p(int p){
  for(int i=0;i<7;i++){
    int c=pc[p][i];
    occ[c]=1;
  }
  for(int i=0;i<7;i++){
    int c=pc[p][i];
    for(int k=cs_off[c];k<cs_off[c+1];k++){
      int q=cs_list[k];
      if(blocked[q]==0){
        blocked[q]=1;
        for(int j=0;j<7;j++) freeCnt[pc[q][j]]--;
      } else blocked[q]++;
    }
  }
}
static void unplace_p(int p){
  for(int i=0;i<7;i++){
    int c=pc[p][i];
    for(int k=cs_off[c];k<cs_off[c+1];k++){
      int q=cs_list[k];
      blocked[q]--;
      if(blocked[q]==0){
        for(int j=0;j<7;j++) freeCnt[pc[q][j]]++;
      }
    }
  }
  for(int i=0;i<7;i++) occ[pc[p][i]]=0;
}

static void save(void){
  memcpy(bestpcs,curpcs,sizeof(int)*7*curcount);
  best=curcount;
  solutionFound=1;
  FILE*f=fopen("/work/best.txt","w");
  for(int i=0;i<best;i++){
    for(int j=0;j<7;j++){
      int c=bestpcs[i][j];
      fprintf(f,"%d %d",c%N,c/N);
      if(j<6) fputc(' ',f);
    }
    fputc('\n',f);
  }
  fclose(f);
}

static int dfs(int pieces,int holesLeft){
  nodes++;
  if((nodes&0x3ffff)==0 && nodelimit && nodes>nodelimit) return 2;
  if(pieces>best) save();
  if(pieces==target) return 1;
  int emptycnt=0;
  int minc=-1,minv=1<<30;
  for(int c=0;c<NC;c++){
    if(occ[c]||hole[c]) continue;
    emptycnt++;
    int v=freeCnt[c];
    if(v<minv){ minv=v; minc=c; }
  }
  if(minc<0) return 0;
  if(emptycnt < 7*(target-pieces)) return 0;
  if(pieces>=3){int z=0; for(int c=0;c<NC;c++) if(!occ[c]&&!hole[c]&&freeCnt[c]==0) z++; fprintf(stderr,"node %lld pieces=%d empty=%d minv=%d minc=(%d,%d) zeros=%d\n",nodes,pieces,emptycnt,minv,minc%N,minc/N,z);}
  if(minv==0){
    if(holesLeft<=0) return 0;
    /* also check if any other zero-option cell count exceeds holes */
    int zeros=0;
    for(int c=0;c<NC;c++) if(!occ[c]&&!hole[c]&&freeCnt[c]==0) zeros++;
    if(zeros>holesLeft) return 0;
    hole[minc]=1;
    int r=dfs(pieces,holesLeft-1);
    hole[minc]=0;
    return r;
  }
  /* branch on placements covering minc, sorted by rank */
  int start=cs_off[minc],end=cs_off[minc+1];
  /* simple selection: try in order of orank using repeated min (insertion) */
  static int cand[MAXP]; static int crank[MAXP];
  int m=0;
  for(int k=start;k<end;k++){
    int q=cs_list[k];
    if(blocked[q]==0){
      /* insert sorted by rank */
      int r=orank[q];
      int i=m-1;
      while(i>=0 && crank[i]>r){ cand[i+1]=cand[i]; crank[i+1]=crank[i]; i--; }
      cand[i+1]=q; crank[i+1]=r; m++;
    }
  }
  for(int i=0;i<m;i++){
    int q=cand[i];
    place_p(q);
    int saveid=curcount;
    for(int j=0;j<7;j++) curpcs[curcount][j]=pc[q][j];
    curcount++;
    int r=dfs(pieces+1,holesLeft);
    curcount=saveid;
    unplace_p(q);
    if(r) return r;
  }
  return 0;
}

int main(int argc,char**argv){
  target = argc>1?atoi(argv[1]):315;
  int seed = argc>2?atoi(argv[2]):1;
  long long nl = argc>3?atoll(argv[3]):0;
  rngstate=seed*7919+13;
  genshapes();
  fprintf(stderr,"shapes=%d\n",ns);
  for(int s=0;s<ns;s++){
    int w=0,h=0;
    for(int i=0;i<7;i++){ if(shapes[s][i][0]>w)w=shapes[s][i][0]; if(shapes[s][i][1]>h)h=shapes[s][i][1]; }
    for(int dx=0;dx+w<N;dx++)for(int dy=0;dy+h<N;dy++){
      if(np>=MAXP){ fprintf(stderr,"overflow\n"); return 1; }
      for(int i=0;i<7;i++) pc[np][i]=(shapes[s][i][1]+dy)*N + (shapes[s][i][0]+dx);
      np++;
    }
  }
  fprintf(stderr,"placements=%d\n",np);
  /* build CSR */
  memset(cs_off,0,sizeof(int)*(NC+1));
  for(int p=0;p<np;p++) for(int i=0;i<7;i++) cs_off[pc[p][i]+1]++;
  for(int c=0;c<NC;c++) cs_off[c+1]+=cs_off[c];
  cs_list=malloc(sizeof(int)*cs_off[NC]);
  int *fill=malloc(sizeof(int)*NC);
  memcpy(fill,cs_off,sizeof(int)*NC);
  for(int p=0;p<np;p++) for(int i=0;i<7;i++) cs_list[fill[pc[p][i]]++]=p;
  free(fill);
  for(int c=0;c<NC;c++) freeCnt[c]=cs_off[c+1]-cs_off[c];
  /* random order */
  for(int p=0;p<np;p++) order[p]=p;
  for(int p=np-1;p>0;p--){ int j=rnd()%(p+1); int t=order[p]; order[p]=order[j]; order[j]=t; }
  for(int p=0;p<np;p++) orank[order[p]]=p;
  nodelimit=nl;
  int r=dfs(0, NC-7*target);
  fprintf(stderr,"result=%d best=%d nodes=%lld\n",r,best,nodes);
  return 0;
}
