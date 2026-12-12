#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <string.h>
#include <time.h>

int n;
int L[20][20];
int pos[20][20];
int pi[20][20][20];
int tt[20][20];

static unsigned long long rs=88172645463325252ULL;
static inline unsigned long long rnd(){rs^=rs<<13;rs^=rs>>7;rs^=rs<<17;return rs;}
static inline int rint_(int m){return (int)(rnd()%(unsigned long long)m);}
static inline double rndd(){return (rnd()>>11)*(1.0/9007199254740992.0);}

void setcell(int i,int c,int v){ pos[i][L[i][c]]=-1; L[i][c]=v; pos[i][v]=c; }

void recompute_all(){
  for(int i=0;i<n;i++)for(int s=0;s<n;s++)pos[i][s]=-1;
  for(int i=0;i<n;i++)for(int c=0;c<n;c++)pos[i][L[i][c]]=c;
  for(int i=0;i<n;i++)for(int j=i+1;j<n;j++){
    for(int c=0;c<n;c++)pi[i][j][c]=pos[j][L[i][c]];
    int cnt=0;
    for(int c=0;c<n;c++){int c2=pi[i][j][c]; if(c2!=c&&pi[i][j][c2]==c)cnt++;}
    tt[i][j]=cnt/2;
  }
}
int score(){int s=0;for(int i=0;i<n;i++)for(int j=i+1;j<n;j++)s+=tt[i][j];return s;}

int is_latin(){
  for(int i=0;i<n;i++){int m=0;for(int c=0;c<n;c++){if(L[i][c]<0||L[i][c]>=n)return 0;if(m&(1<<L[i][c]))return 0;m|=1<<L[i][c];}}
  for(int c=0;c<n;c++){int m=0;for(int i=0;i<n;i++){if(m&(1<<L[i][c]))return 0;m|=1<<L[i][c];}}
  return 1;
}

void upd_pair(int i,int j){ /* i<j */
  for(int c=0;c<n;c++)pi[i][j][c]=pos[j][L[i][c]];
  int cnt=0;
  for(int c=0;c<n;c++){int c2=pi[i][j][c]; if(c2!=c&&pi[i][j][c2]==c)cnt++;}
  tt[i][j]=cnt/2;
}

/* pick a random cycle of length>=3 of permutation p (of size n); store in cyc, return len */
int pickcycle(int p[20],int*cyc){
  int seen[20];for(int i=0;i<n;i++)seen[i]=0;
  int cand[20][20],cl[20],nc=0;
  for(int s=0;s<n;s++){ if(seen[s])continue;
    int cur=s;int len=0;while(!seen[cur]){seen[cur]=1;cand[nc][len++]=cur;cur=p[cur];}
    cl[nc]=len;nc++;
  }
  int tot=0;for(int q=0;q<nc;q++)if(cl[q]>=3)tot++;
  if(!tot)return 0;
  int pick=rint_(tot);
  for(int q=0;q<nc;q++)if(cl[q]>=3){ if(pick==0){for(int z=0;z<cl[q];z++)cyc[z]=cand[q][z];return cl[q];} pick--; }
  return 0;
}

void save(const char*path){
  FILE*f=fopen(path,"w");
  for(int i=0;i<n;i++){for(int c=0;c<n;c++)fprintf(f,c?" %d":"%d",L[i][c]);fprintf(f,"\n");}
  fclose(f);
}
void load(const char*path){
  FILE*f=fopen(path,"r"); if(!f){printf("no file %s\n",path);exit(1);}
  for(int i=0;i<n;i++)for(int c=0;c<n;c++)if(fscanf(f,"%d",&L[i][c])!=1){printf("read err\n");exit(1);}
  fclose(f);
}

int bestscore=-1; int bestL[20][20];

int main(int argc,char**argv){
  n=atoi(argv[1]);
  const char*start = argc>2?argv[2]:0;
  const char*out = argc>3?argv[3]:"best.txt";
  long iters = argc>4?atol(argv[4]):2000000;
  double T0 = argc>5?atof(argv[5]):1.2;
  double T1 = argc>6?atof(argv[6]):0.02;
  rs ^= (unsigned long long)time(0)*1000003ULL;
  if(start) load(start);
  else { for(int i=0;i<n;i++)for(int c=0;c<n;c++)L[i][c]=(i+c)%n; }
  recompute_all();
  int cur=score();
  if(is_latin()){bestscore=cur;memcpy(bestL,L,sizeof L);save(out);}
  printf("start score %d\n",cur);
  int cyc[20];
  for(long it=0; it<iters; it++){
    double T=T0*pow(T1/T0,(double)it/(double)iters);
    int i=rint_(n), j=rint_(n); if(i==j)continue; if(i>j){int tmp=i;i=j;j=tmp;}
    int len=pickcycle(pi[i][j],cyc);
    if(len<3)continue;
    /* apply swap on rows i,j for columns in cyc */
    for(int z=0;z<len;z++){int c=cyc[z];int a=L[i][c],b=L[j][c];setcell(i,c,b);setcell(j,c,a);}
    /* recompute affected pairs */
    int oldsum=0,newsum=0;
    for(int k=0;k<n;k++){ if(k==i||k==j)continue;
      int a=i<k?i:k, b=i<k?k:i; oldsum+=tt[a][b];
      a=j<k?j:k; b=j<k?k:j; oldsum+=tt[a][b];
    }
    for(int k=0;k<n;k++){ if(k==i||k==j)continue;
      int a=i<k?i:k, b=i<k?k:i; upd_pair(a,b);
      a=j<k?j:k; b=j<k?k:j; upd_pair(a,b);
    }
    for(int k=0;k<n;k++){ if(k==i||k==j)continue;
      int a=i<k?i:k, b=i<k?k:i; newsum+=tt[a][b];
      a=j<k?j:k; b=j<k?k:j; newsum+=tt[a][b];
    }
    int d=newsum-oldsum;
    if(d>=0 || rndd()<exp(d/T)){
      cur+=d;
      if(cur>bestscore && is_latin()){bestscore=cur;memcpy(bestL,L,sizeof L);save(out);
        printf("it %ld new best %d\n",it,bestscore);fflush(stdout);}
    } else {
      for(int z=0;z<len;z++){int c=cyc[z];int a=L[i][c],b=L[j][c];setcell(i,c,b);setcell(j,c,a);}
      for(int k=0;k<n;k++){ if(k==i||k==j)continue;
        int a=i<k?i:k, b=i<k?k:i; upd_pair(a,b);
        a=j<k?j:k; b=j<k?k:j; upd_pair(a,b);
      }
    }
  }
  printf("final best %d\n",bestscore);
  return 0;
}
