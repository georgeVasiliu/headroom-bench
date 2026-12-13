#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>

#define MAXN 20
static int n = 20;
static int L[MAXN][MAXN];
static int C[MAXN][MAXN];
static long long total = 0, besttotal = -1;
static int bestL[MAXN][MAXN];
static unsigned long long rs;

static inline unsigned long long rnd64(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline int rndi(int m){ return (int)(rnd64()%(unsigned)m); }
static inline double rnd01(void){ return (double)(rnd64()>>11)*(1.0/9007199254740992.0); }

static int paircount(int a,int b){
  int sig[MAXN];
  for(int c=0;c<n;c++) sig[L[a][c]]=L[b][c];
  int t=0;
  for(int s=0;s<n;s++){ int u=sig[s]; if(u>s&&sig[u]==s) t++; }
  return t;
}
static void fullcount(void){
  total=0;
  for(int a=0;a<n;a++)for(int b=a+1;b<n;b++){ C[a][b]=paircount(a,b); total+=C[a][b]; }
}
static void saveL(int M[MAXN][MAXN], const char*path){
  FILE*f=fopen(path,"w");
  for(int r=0;r<n;r++){ for(int c=0;c<n;c++){ if(c) fputc(' ',f); fprintf(f,"%d",M[r][c]); } fputc('\n',f);}
  fclose(f);
}
static void readL(const char*path){
  FILE*f=fopen(path,"r");
  if(!f){ fprintf(stderr,"cannot open %s\n",path); exit(1);}
  for(int r=0;r<n;r++)for(int c=0;c<n;c++) if(fscanf(f,"%d",&L[r][c])!=1){ fprintf(stderr,"bad file\n"); exit(1);}
  fclose(f);
}
static void init_dihedral(void){
  int m=n/2;
  for(int i=0;i<m;i++)for(int a=0;a<2;a++)for(int j=0;j<m;j++)for(int b=0;b<2;b++){
    int idx_r=i*2+a, idx_c=j*2+b;
    int p = (a==0)? (i+j)%m : ((i - j)%m + m)%m;
    L[idx_r][idx_c] = p*2 + (a+b)%2;
  }
}
static int rnd_latin(int M[MAXN][MAXN]){
  int usedR[MAXN]={0},usedC[MAXN]={0};
  int pos=0; int val[MAXN*MAXN]; int tries[MAXN*MAXN];
  for(int i=0;i<n*n;i++) tries[i]=0;
  long long guard=0;
  while(pos>=0 && pos<n*n){
    if(++guard>50000000LL) return 0;
    int r=pos/n, c=pos%n; int ok=0;
    while(tries[pos]<n){
      int s=rndi(n); tries[pos]++;
      if(!(usedR[r]>>s&1) && !(usedC[c]>>s&1)){ val[pos]=s; usedR[r]|=1<<s; usedC[c]|=1<<s; ok=1; break; }
    }
    if(ok){ pos++; if(pos<n*n) tries[pos]=0; }
    else { tries[pos]=0; pos--; if(pos>=0){ int r2=pos/n,c2=pos%n; usedR[r2]&=~(1<<val[pos]); usedC[c2]&=~(1<<val[pos]); } }
  }
  if(pos<0) return 0;
  for(int i=0;i<n*n;i++) M[i/n][i%n]=val[i];
  return 1;
}

/* move machinery: returns delta, applies move; caller may undo with undomove */
static int aff[MAXN*MAXN][2]; static int naff;
static int sw[MAXN*MAXN][3]; static int nsw; static int lasttype;

static void undomove(void){
  if(lasttype<4){ for(int i=0;i<nsw;i++){ int r1=sw[i][0],r2=sw[i][1],c=sw[i][2]; int t=L[r1][c]; L[r1][c]=L[r2][c]; L[r2][c]=t; } }
  else { for(int i=0;i<nsw;i++){ int r1=sw[i][0],c1=sw[i][1],c2=sw[i][2]; int t=L[r1][c1]; L[r1][c1]=L[r1][c2]; L[r1][c2]=t; } }
  for(int i=0;i<naff;i++) C[aff[i][0]][aff[i][1]]=paircount(aff[i][0],aff[i][1]);
}

static int domove(int type){ /* type 0..9; returns delta, or -1000 if no move done */
  naff=0; nsw=0; lasttype=type;
  if(type<4){
    int a=rndi(n), b=rndi(n); if(a==b) return -1000; if(a>b){int t=a;a=b;b=t;}
    int pos2[MAXN], p[MAXN];
    for(int c=0;c<n;c++) pos2[L[b][c]]=c;
    for(int c=0;c<n;c++) p[c]=pos2[L[a][c]];
    int c0=rndi(n), x=c0;
    do{ int t=L[a][x]; L[a][x]=L[b][x]; L[b][x]=t; sw[nsw][0]=a; sw[nsw][1]=b; sw[nsw][2]=x; nsw++; x=p[x]; }while(x!=c0);
    for(int y=0;y<n;y++){ if(y==a||y==b) continue; aff[naff][0]=a<y?a:y; aff[naff][1]=a<y?y:a; naff++; aff[naff][0]=b<y?b:y; aff[naff][1]=b<y?y:b; naff++; }
    aff[naff][0]=a; aff[naff][1]=b; naff++;
  } else if(type<7){
    int a=rndi(n), b=rndi(n); if(a==b) return -1000;
    int pos2[MAXN], p[MAXN];
    for(int r=0;r<n;r++) pos2[L[r][a]]=r;
    for(int r=0;r<n;r++) p[r]=pos2[L[r][b]];
    int r0=rndi(n), x=r0; int inS[MAXN]={0};
    do{ int t=L[x][a]; L[x][a]=L[x][b]; L[x][b]=t; sw[nsw][0]=x; sw[nsw][1]=a; sw[nsw][2]=b; nsw++; inS[x]=1; x=p[x]; }while(x!=r0);
    for(int u=0;u<n;u++)for(int v=u+1;v<n;v++) if(inS[u]||inS[v]){ aff[naff][0]=u; aff[naff][1]=v; naff++; }
  } else {
    int x=rndi(n), y=rndi(n); if(x==y) return -1000;
    int cx[MAXN], cy[MAXN], q[MAXN];
    for(int r=0;r<n;r++){ for(int c=0;c<n;c++){ if(L[r][c]==x) cx[r]=c; else if(L[r][c]==y) cy[r]=c; } }
    for(int r=0;r<n;r++){ int rr=0; for(int r2=0;r2<n;r2++) if(L[r2][cx[r]]==y){ rr=r2; break; } q[r]=rr; }
    int r0=rndi(n), u=r0; int inS[MAXN]={0};
    do{ int t=L[u][cx[u]]; L[u][cx[u]]=L[u][cy[u]]; L[u][cy[u]]=t; sw[nsw][0]=u; sw[nsw][1]=cx[u]; sw[nsw][2]=cy[u]; nsw++; inS[u]=1; u=q[u]; }while(u!=r0);
    for(int a2=0;a2<n;a2++)for(int b2=a2+1;b2<n;b2++) if(inS[a2]||inS[b2]){ aff[naff][0]=a2; aff[naff][1]=b2; naff++; }
  }
  long long old=0, nw=0;
  for(int i=0;i<naff;i++) old+=C[aff[i][0]][aff[i][1]];
  for(int i=0;i<naff;i++){ int v=paircount(aff[i][0],aff[i][1]); C[aff[i][0]][aff[i][1]]=v; nw+=v; }
  return (int)(nw-old);
}

int main(int argc,char**argv){
  if(argc<7){ fprintf(stderr,"usage: %s n seed inittype timelimit outpath mode [inpath] [param]\n",argv[0]); return 1;}
  n=atoi(argv[1]); rs=(unsigned long long)strtoull(argv[2],0,10)*2654435761u+12345u; if(!rs) rs=88172645463325252ULL;
  int inittype=atoi(argv[3]); double tlim=atof(argv[4]); const char*out=argv[5]; int mode=atoi(argv[6]);
  const char*inpath = (argc>7)? argv[7] : 0;
  double param = (argc>8)? atof(argv[8]) : 1.0;
  for(int i=0;i<10;i++) rnd64();
  if(inittype==0) init_dihedral();
  else if(inittype==1){ while(!rnd_latin(L)) {} }
  else if(inittype==2) readL(inpath);
  else if(inittype==3){ for(int r=0;r<n;r++)for(int c=0;c<n;c++) L[r][c]=(r+c)%n; }
  fullcount();
  besttotal=total; memcpy(bestL,L,sizeof(L)); saveL(bestL,out);
  clock_t t0=clock();
  long long iter=0;
  if(mode==0){ /* SA */
    double T=param;
    while(1){
      if((iter&255)==0){ double el=(double)(clock()-t0)/CLOCKS_PER_SEC; if(el>tlim) break; }
      iter++;
      int d=domove(rndi(10)); if(d==-1000) continue;
      int accept = (d>0) || (d==0 && rndi(4)!=0) || (d<0 && rnd01()<exp((double)d/T));
      if(accept) total+=d; else undomove();
      if(total>besttotal){ besttotal=total; memcpy(bestL,L,sizeof(L)); saveL(bestL,out); }
    }
  } else { /* iterated local search */
    int maxfails = (int)param; if(maxfails<10) maxfails=10;
    int kick = (argc>9)? atoi(argv[9]) : 4;
    while(1){
      double el=(double)(clock()-t0)/CLOCKS_PER_SEC; if(el>tlim) break;
      int fails=0;
      while(fails<maxfails){
        iter++;
        int d=domove(rndi(10)); if(d==-1000){ continue; }
        if(d>0 || (d==0 && rndi(2))){ total+=d; fails=0; }
        else { undomove(); fails++; }
      }
      if(total>besttotal){ besttotal=total; memcpy(bestL,L,sizeof(L)); saveL(bestL,out); }
      /* kick: restart from best and apply random moves */
      memcpy(L,bestL,sizeof(L)); fullcount();
      for(int i=0;i<kick;i++){ int d=domove(rndi(10)); if(d!=-1000) total+=d; }
    }
  }
  if(total>besttotal){ besttotal=total; memcpy(bestL,L,sizeof(L)); }
  saveL(bestL,out);
  printf("best %lld  iters %lld\n",besttotal,iter);
  return 0;
}
