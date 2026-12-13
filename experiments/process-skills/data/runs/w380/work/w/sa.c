#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>

#define N 20
typedef long long ll;

static int L[N][N];
static int pos[N][N];     // pos[r][x]=col
static int colpos[N][N];  // colpos[c][x]=row
static int ps[N][N];
static ll total=0;
static int bestL[N][N];
static ll bestTotal=-1;
static const char *outfile;

static inline int cyc2(int a,int b){
  const int *pa=pos[a]; const int *Lb=L[b];
  int cnt=0;
  for(int x=0;x<N;x++){
    int y=Lb[pa[x]];
    if(y!=x && Lb[pa[y]]==x) cnt++;
  }
  return cnt>>1;
}
static void build_aux(void){
  for(int r=0;r<N;r++)for(int c=0;c<N;c++){pos[r][L[r][c]]=c; colpos[c][L[r][c]]=r;}
}
static void full_score(void){
  total=0;
  for(int a=0;a<N;a++)for(int b=0;b<N;b++)ps[a][b]=0;
  for(int a=0;a<N;a++)for(int b=a+1;b<N;b++){int v=cyc2(a,b);ps[a][b]=ps[b][a]=v;total+=v;}
}
static void recompute_rows(const int*rows,int m){
  for(int i=0;i<m;i++){
    int r=rows[i];
    for(int s=0;s<N;s++) if(s!=r){
      int v=cyc2(r,s);
      total += (ll)v - ps[r][s];
      ps[r][s]=v; ps[s][r]=v;
    }
  }
}
static void save(void){
  if(total>bestTotal){ bestTotal=total; memcpy(bestL,L,sizeof L);
    FILE*f=fopen(outfile,"w");
    for(int r=0;r<N;r++){for(int c=0;c<N;c++)fprintf(f,c?" %d":"%d",L[r][c]);fputc('\n',f);}
    fclose(f);
  }
}
static void load_best(void){
  memcpy(L,bestL,sizeof L); build_aux(); full_score();
}

/* state save/restore for rejection */
typedef struct { int L[N][N]; int pos[N][N]; int colpos[N][N]; int ps[N][N]; ll total; } State;
static State st;

int main(int argc,char**argv){
  unsigned seed = argc>1?(unsigned)atoi(argv[1]):12345;
  double TL = argc>2?atof(argv[2]):30.0;
  double T0 = argc>3?atof(argv[3]):2.0;
  double T1 = argc>4?atof(argv[4]):0.15;
  outfile = argc>5?argv[5]:"/work/w/best.txt";
  srand(seed);
  /* dihedral table */
  for(int i=0;i<N;i++)for(int j=0;j<N;j++){
    int a=i/2,b=i%2,c=j/2,d=j%2;
    int aa=(a + (b? (10-c)%10 : c))%10;
    L[i][j]=2*aa + ((b+d)%2);
  }
  build_aux(); full_score();
  memcpy(bestL,L,sizeof L); bestTotal=total;
  { FILE*f=fopen(outfile,"w");
    for(int r=0;r<N;r++){for(int c=0;c<N;c++)fprintf(f,c?" %d":"%d",L[r][c]);fputc('\n',f);}
    fclose(f);}
  clock_t t0=clock();
  long long iters=0, acc=0;
  double T=T0;
  int cyc[N];
  while(1){
    if((iters&1023)==0){
      double el=(double)(clock()-t0)/CLOCKS_PER_SEC;
      if(el>TL) break;
      /* exponential cooling */
      T = T0*pow(T1/T0, el/TL);
    }
    memcpy(&st.L,L,sizeof L);
    int kind = rand()%100;
    int changed[N*2]; int m=0;
    if(kind<60){
      /* row move */
      int r1=rand()%N,r2=rand()%N; if(r1==r2) r2=(r2+1)%N;
      int x0=rand()%N,k=0,x=x0;
      do{ cyc[k++]=x; x=L[r2][pos[r1][x]]; }while(x!=x0 && k<N);
      if(k<2){ iters++; continue; }
      for(int i=0;i<k;i++){ int c=pos[r1][cyc[i]]; int t=L[r1][c]; L[r1][c]=L[r2][c]; L[r2][c]=t; }
      for(int i=0;i<k;i++){ int c=pos[r1][cyc[i]]; colpos[c][L[r1][c]]=r1; colpos[c][L[r2][c]]=r2; }
      for(int c=0;c<N;c++){ pos[r1][L[r1][c]]=c; pos[r2][L[r2][c]]=c; }
      changed[m++]=r1; changed[m++]=r2;
    } else if(kind<85){
      /* column move */
      int c1=rand()%N,c2=rand()%N; if(c1==c2) c2=(c2+1)%N;
      int r0=rand()%N,k=0,r=r0;
      do{ cyc[k++]=r; r=colpos[c2][L[r][c1]]; }while(r!=r0 && k<N);
      if(k<2){ iters++; continue; }
      for(int i=0;i<k;i++){ int t=L[cyc[i]][c1]; L[cyc[i]][c1]=L[cyc[i]][c2]; L[cyc[i]][c2]=t; }
      for(int i=0;i<k;i++){ int rr=cyc[i]; colpos[c1][L[rr][c1]]=rr; colpos[c2][L[rr][c2]]=rr;
        pos[rr][L[rr][c1]]=c1; pos[rr][L[rr][c2]]=c2; changed[m++]=rr; }
    } else {
      /* symbol move */
      int s1=rand()%N,s2=rand()%N; if(s1==s2) s2=(s2+1)%N;
      int c0=rand()%N,k=0,c=c0;
      do{ cyc[k++]=c; c=pos[colpos[c][s1]][s2]; }while(c!=c0 && k<N);
      if(k<2){ iters++; continue; }
      for(int i=0;i<k;i++){
        int cc=cyc[i]; int r1=colpos[cc][s1], r2=colpos[cc][s2];
        L[r1][cc]=s2; L[r2][cc]=s1;
        pos[r1][s2]=cc; pos[r2][s1]=cc;
        colpos[cc][s1]=r2; colpos[cc][s2]=r1;
        changed[m++]=r1; changed[m++]=r2;
      }
    }
    ll old=total;
    recompute_rows(changed,m);
    ll d=total-old;
    int accept = d>=0;
    if(!accept){ double p=exp((double)d/T); if((double)rand()/RAND_MAX < p) accept=1; }
    if(accept){ acc++; save(); }
    else { memcpy(L,st.L,sizeof L); memcpy(pos,st.pos,sizeof pos); memcpy(colpos,st.colpos,sizeof colpos);
           memcpy(ps,st.ps,sizeof ps); total=st.total; }
    iters++;
  }
  printf("seed=%u TL=%.1f iters=%lld acc=%lld best=%lld\n",seed,TL,iters,acc,bestTotal);
  return 0;
}
