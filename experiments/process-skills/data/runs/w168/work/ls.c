#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>

#define MAXN 24
int n;
int L[MAXN][MAXN], pos[MAXN][MAXN];

static inline int tpair(int i,int j){
  int c=0;
  for(int s=0;s<n;s++){int t=L[j][pos[i][s]];if(t>s&&L[j][pos[i][t]]==s)c++;}
  return c;
}
int score(){int s=0;for(int i=0;i<n;i++)for(int j=i+1;j<n;j++)s+=tpair(i,j);return s;}
void buildpos(){for(int r=0;r<n;r++)for(int c=0;c<n;c++)pos[r][L[r][c]]=c;}

/* transpositions of q o p^{-1} for row arrays p,q of length n */
static int posb[MAXN];
static inline int trow(const int*p,const int*q){
  for(int c=0;c<n;c++)posb[p[c]]=c;
  int cnt=0;
  for(int s=0;s<n;s++){int t=q[posb[s]];if(t>s&&q[posb[t]]==s)cnt++;}
  return cnt;
}

/* ---------- exact enumeration of reduced Latin squares ---------- */
long long enumcount; int bestsc; int bestL[MAXN][MAXN];
int rowused[MAXN][MAXN], colused[MAXN][MAXN];
void rec(int r,int c){
  if(r==n){ buildpos(); int s=score(); if(s>bestsc){bestsc=s;memcpy(bestL,L,sizeof(L));} enumcount++; return; }
  if(c==n){ rec(r+1,1); return; }
  for(int v=0;v<n;v++){
    if(rowused[r][v]||colused[c][v])continue;
    rowused[r][v]=colused[c][v]=1; L[r][c]=v;
    if(c+1<n) rec(r,c+1); else rec(r+1,1);
    rowused[r][v]=colused[c][v]=0;
  }
}
void enumerate(int nn){
  n=nn; memset(rowused,0,sizeof(rowused)); memset(colused,0,sizeof(colused));
  for(int i=0;i<n;i++){L[0][i]=i; rowused[0][i]=1; colused[i][i]=1;}
  for(int i=0;i<n;i++){L[i][0]=i; rowused[i][i]=1; colused[0][i]=1;}
  enumcount=0; bestsc=-1;
  rec(1,1);
  buildpos();
  printf("order %d: reduced count %lld, max intercalates %d\n",n,enumcount,bestsc);
  for(int i=0;i<n;i++){for(int j=0;j<n;j++)printf("%d ",bestL[i][j]);printf("\n");}
}

int loadfile(const char*fn){
  FILE*f=fopen(fn,"r"); if(!f){perror(fn);return 0;}
  int cnt=0,row[MAXN];
  while(cnt<MAXN){
    int m=0,x;
    while(m<n && fscanf(f,"%d",&x)==1){ row[m++]=x; }
    if(m==0)break;
    if(m!=n){printf("bad row\n");return 0;}
    for(int j=0;j<n;j++)L[cnt][j]=row[j];
    cnt++;
  }
  fclose(f); return cnt==n;
}
void savefile(const char*fn){FILE*f=fopen(fn,"w");for(int i=0;i<n;i++){for(int j=0;j<n;j++)fprintf(f,j?" %d":"%d",L[i][j]);fprintf(f,"\n");}fclose(f);}

/* ---------- SA ---------- */
unsigned long long rngstate=88172645463325252ULL;
static inline unsigned long long xr(){rngstate^=rngstate<<13;rngstate^=rngstate>>7;rngstate^=rngstate<<17;return rngstate;}
static inline int rnd(int m){return (int)(xr()%(unsigned long long)m);}
static inline double rndd(){return (double)(xr()>>11)*(1.0/9007199254740992.0);}

int adj[MAXN][MAXN], adjsz[MAXN];
int ownerS[MAXN], vis[MAXN];
int aug(int c){
  for(int k=0;k<adjsz[c];k++){int s=adj[c][k];
    if(vis[s])continue; vis[s]=1;
    if(ownerS[s]==-1||aug(ownerS[s])){ownerS[s]=c;return 1;}
  }
  return 0;
}

int search(int nn,int kmax,int iters,unsigned long long seed,const char*init,const char*out,double T0,double T1){
  n=nn; rngstate=seed?seed:1;
  if(!loadfile(init))return 1;
  buildpos();
  int cur=score(); int best=cur; savefile(out);
  printf("init score %d\n",cur);
  int R[MAXN],inR[MAXN],newrow[MAXN][MAXN],oldrow[MAXN][MAXN],match[MAXN][MAXN],invm[MAXN][MAXN];
  int used[MAXN],ord[MAXN],cyc[MAXN],seen[MAXN];
  for(int it=0;it<iters;it++){
    double T = T0*pow(T1/T0,(double)it/(double)iters);
    int kk=1+rnd(kmax); if(kk>n)kk=n;
    for(int i=0;i<n;i++)inR[i]=0;
    int got=0;
    while(got<kk){int r=rnd(n); if(!inR[r]){inR[r]=1;R[got++]=r;}}
    for(int c=0;c<n;c++){
      memset(used,0,sizeof(int)*n);
      for(int i=0;i<n;i++) if(!inR[i]) used[L[i][c]]=1;
      int cnt=0;
      for(int s=0;s<n;s++) if(!used[s]) adj[c][cnt++]=s;
      adjsz[c]=cnt;
    }
    for(int m=0;m<kk;m++){
      for(int s=0;s<n;s++)ownerS[s]=-1;
      for(int c=0;c<n;c++)ord[c]=c;
      for(int c=n-1;c>0;c--){int j=rnd(c+1);int t=ord[c];ord[c]=ord[j];ord[j]=t;}
      for(int oi=0;oi<n;oi++){int c=ord[oi]; memset(vis,0,sizeof(int)*n); if(!aug(c)){return 1;} }
      for(int s=0;s<n;s++){int c=ownerS[s]; match[m][c]=s;}
      for(int s=0;s<n;s++){int c=ownerS[s];
        for(int z=0;z<adjsz[c];z++) if(adj[c][z]==s){adj[c][z]=adj[c][adjsz[c]-1];adjsz[c]--;break;}
      }
    }
    int flips=1+rnd(2);
    for(int fi=0;fi<flips;fi++){
      int a=rnd(kk),b=rnd(kk);
      if(a==b){ if(kk<2)break; b=(a+1)%kk; }
      for(int c=0;c<n;c++) invm[b][match[b][c]]=c;
      memset(seen,0,sizeof(int)*n);
      int any=0,start=rnd(n);
      for(int cc=0;cc<n;cc++){
        int c=(start+cc)%n;
        if(seen[c])continue;
        int len=0,cur2=c;
        while(!seen[cur2]){seen[cur2]=1;cyc[len++]=cur2;cur2=invm[b][match[a][cur2]];}
        int doit=(rnd(2)==0);
        if(!any&&cc==n-1)doit=1;
        if(doit){any=1;for(int z=0;z<len;z++){int q=cyc[z];int t=match[a][q];match[a][q]=match[b][q];match[b][q]=t;}}
      }
    }
    for(int i=0;i<kk;i++){
      int r=R[i];
      memcpy(oldrow[i],L[r],sizeof(int)*n);
      for(int c=0;c<n;c++) newrow[i][c]=match[i][c];
    }
    int delta=0;
    for(int i=0;i<kk;i++)for(int j=0;j<n;j++){
      if(inR[j])continue;
      delta += trow(newrow[i],L[j]) - trow(oldrow[i],L[j]);
    }
    for(int i=0;i<kk;i++)for(int l=i+1;l<kk;l++)
      delta += trow(newrow[i],newrow[l]) - trow(oldrow[i],oldrow[l]);
    if(delta>0 || (delta==0) || (rndd()<exp((double)delta/T))){
      for(int i=0;i<kk;i++){int r=R[i]; memcpy(L[r],newrow[i],sizeof(int)*n);
        for(int c=0;c<n;c++) pos[r][L[r][c]]=c;}
      cur+=delta;
      if(cur>best){best=cur; savefile(out); printf("it %d best %d\n",it,best); fflush(stdout);}
    }
  }
  printf("final best %d (cur %d)\n",best,cur);
  return 0;
}

void product(const char*f1,int n1,const char*f2,int n2,const char*out){
  static int A[MAXN][MAXN],B[MAXN][MAXN];
  n=n1; loadfile(f1); memcpy(A,L,sizeof(A));
  n=n2; loadfile(f2); memcpy(B,L,sizeof(B));
  n=n1*n2;
  for(int r=0;r<n;r++)for(int c=0;c<n;c++){
    int r1=r/n2,r2=r%n2,c1=c/n2,c2=c%n2;
    L[r][c]=A[r1][c1]*n2+B[r2][c2];
  }
  buildpos();
  printf("product score %d\n",score());
  savefile(out);
}

int main(int argc,char**argv){
  if(argc<2){printf("usage: enum n | score n file | sa n kmax iters seed init out T0 T1 | product f1 n1 f2 n2 out\n");return 1;}
  if(!strcmp(argv[1],"enum")){ enumerate(atoi(argv[2])); return 0; }
  if(!strcmp(argv[1],"score")){ n=atoi(argv[2]); if(!loadfile(argv[3]))return 1; buildpos(); printf("SCORE %d\n",score()); return 0; }
  if(!strcmp(argv[1],"sa")){ return search(atoi(argv[2]),atoi(argv[3]),atoi(argv[4]),strtoull(argv[5],0,10),argv[6],argv[7],atof(argv[8]),atof(argv[9])); }
  if(!strcmp(argv[1],"product")){ product(argv[2],atoi(argv[3]),argv[4],atoi(argv[5]),argv[6]); return 0; }
  return 0;
}
