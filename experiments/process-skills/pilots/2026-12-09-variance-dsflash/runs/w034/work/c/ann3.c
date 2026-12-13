#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#define R 31
#define K 16
#define NT 560
static unsigned char M[R][K];
static unsigned char cnt[NT][27];
static int score;
static int T[NT][3];
typedef struct { short t; unsigned char c1,c2,w1,w2,wv; } Ent;
static Ent ent[K][105];
static unsigned long long rs=88172645463325252ULL;
static inline unsigned long long xrand(){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline int rnd(int n){ return (int)(xrand()%(unsigned)n); }
static inline int apply(int r,int c,int newv){
  int old=M[r][c]; int delta=0; const Ent*e=ent[c];
  for(int k=0;k<105;k++){
    int t=e[k].t; int base=e[k].w1*M[r][e[k].c1]+e[k].w2*M[r][e[k].c2];
    int co=base+e[k].wv*old, cn=base+e[k].wv*newv;
    unsigned char*cc=cnt[t];
    if(--cc[co]==0)delta--; if(cc[cn]++==0)delta++;
  }
  M[r][c]=(unsigned char)newv; score+=delta; return delta;
}
static void save(const char*p){FILE*f=fopen(p,"w");for(int r=0;r<R;r++){for(int c=0;c<K;c++){if(c)fputc(' ',f);fputc('0'+M[r][c],f);}fputc('\n',f);}fclose(f);}
static void recompute(){
  memset(cnt,0,sizeof cnt); score=0;
  for(int t=0;t<NT;t++)for(int r=0;r<R;r++){int code=9*M[r][T[t][0]]+3*M[r][T[t][1]]+M[r][T[t][2]];if(cnt[t][code]++==0)score++;}
}
int main(int argc,char**argv){
  long seed=argc>1?atol(argv[1]):1; double secs=argc>2?atof(argv[2]):10.0;
  const char*out=argc>3?argv[3]:"best.txt"; int L=argc>4?atoi(argv[4]):5000;
  const char*in=argc>5?argv[5]:0;
  int pert=argc>6?atoi(argv[6]):0;   // perturbation strength on restart
  long stag=argc>7?atol(argv[7]):2000000;
  rs=88172645463325252ULL^(unsigned long long)(seed*2654435761u+999); if(!rs)rs=7;
  int idx=0; for(int i=0;i<K;i++)for(int j=i+1;j<K;j++)for(int l=j+1;l<K;l++){T[idx][0]=i;T[idx][1]=j;T[idx][2]=l;idx++;}
  for(int c=0;c<K;c++){int n=0;for(int t=0;t<NT;t++){int p=-1;for(int q=0;q<3;q++)if(T[t][q]==c)p=q;if(p<0)continue;
    Ent e;e.t=t;int o1,o2;int w[3]={9,3,1};
    if(p==0){o1=1;o2=2;}else if(p==1){o1=0;o2=2;}else{o1=0;o2=1;}
    e.c1=T[t][o1];e.c2=T[t][o2];e.w1=w[o1];e.w2=w[o2];e.wv=w[p];ent[c][n++]=e;} if(n!=105)return 1;}
  if(in){FILE*f=fopen(in,"r");if(!f){fprintf(stderr,"no init\n");return 1;}
    for(int r=0;r<R;r++)for(int c=0;c<K;c++){int x;if(fscanf(f,"%d",&x)!=1)return 1;M[r][c]=x;}fclose(f);}
  else for(int r=0;r<R;r++)for(int c=0;c<K;c++)M[r][c]=rnd(3);
  recompute(); int best=score; unsigned char BM[R][K]; memcpy(BM,M,sizeof M);
  save(out); fprintf(stderr,"init %d\n",score);
  int*hist=malloc(sizeof(int)*L); for(int i=0;i<L;i++)hist[i]=score;
  clock_t st=clock(); int v=0; long long step=0,lastimp=0;
  while(1){
    if((step&1023)==0){
      if((double)(clock()-st)/CLOCKS_PER_SEC>secs)break;
      if(step-lastimp>stag){ // restart from best with perturbation
        memcpy(M,BM,sizeof M); recompute();
        for(int q=0;q<pert;q++){int r=rnd(R),c=rnd(K);M[r][c]=rnd(3);}
        recompute();
        for(int i=0;i<L;i++)hist[i]=score;
        lastimp=step;
      }
    }
    int r=rnd(R),c=rnd(K),old=M[r][c]; int nv=old+1+rnd(2); if(nv>2)nv-=3;
    int before=score; apply(r,c,nv);
    if(!(score>=before||score>=hist[v]))apply(r,c,old);
    if(score>hist[v])hist[v]=score;
    if(score>best){best=score;memcpy(BM,M,sizeof M);save(out);lastimp=step;}
    v++;if(v==L)v=0;step++;
  }
  fprintf(stderr,"best %d steps %lld\n",best,step);
  printf("%d\n",best); return 0;
}
