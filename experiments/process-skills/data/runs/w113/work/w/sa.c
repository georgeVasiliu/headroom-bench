#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>

int n;
static unsigned char L[40][40];
static int cc[40][40];
static long long total;
static int sig[40], pos2[40], nxt[40], vis[40];
static unsigned long long rs;
static inline unsigned long long rnd(){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline int ri(int k){ return (int)(rnd()%(unsigned long long)k); }

static int twocyc(const unsigned char*a,const unsigned char*b){
  for(int i=0;i<n;i++) sig[a[i]]=b[i];
  int cnt=0;
  for(int x=0;x<n;x++) if(sig[x]>x && sig[sig[x]]==x) cnt++;
  return cnt;
}
static void recompute_all(void){
  total=0;
  for(int r=0;r<n;r++)for(int s=r+1;s<n;s++){ cc[r][s]=twocyc(L[r],L[s]); total+=cc[r][s]; }
}
static void dihedral(void){
  int m=n/2;
  for(int a=0;a<n;a++)for(int b=0;b<n;b++){
    int res;
    if(a<m){ if(b<m) res=(a+b)%m; else res=m+((a+(b-m))%m); }
    else { int x=a-m,y=b; if(b<m) res=m+((x-y)%m+m)%m; else res=((x-(b-m))%m+m)%m; }
    L[a][b]=(unsigned char)res;
  }
}
static void cyclic(void){ for(int a=0;a<n;a++)for(int b=0;b<n;b++) L[a][b]=(unsigned char)((a+b)%n); }
static void check_latin(void){
  for(int r=0;r<n;r++){ int u[40]={0}; for(int c=0;c<n;c++){ if(u[L[r][c]]){printf("NOT LATIN row %d\n",r);exit(1);} u[L[r][c]]=1; } }
  for(int c=0;c<n;c++){ int u[40]={0}; for(int r=0;r<n;r++){ if(u[L[r][c]]){printf("NOT LATIN col %d\n",c);exit(1);} u[L[r][c]]=1; } }
}
/* one cycle-switch move; returns delta */
static long long domove(int r1,int r2,int mode){
  /* tau: column c -> column c' with L[r2][c']==L[r1][c] */
  for(int c=0;c<n;c++) pos2[L[r2][c]]=c;
  for(int c=0;c<n;c++) nxt[c]=pos2[L[r1][c]];
  for(int i=0;i<n;i++) vis[i]=0;
  int cols[40],nc=0;
  /* choose subset of cycles */
  for(int s=0;s<n;s++){
    if(vis[s]) continue;
    int cy[40],cl=0,c=s;
    while(!vis[c]){ vis[c]=1; cy[cl++]=c; c=nxt[c]; }
    int take;
    if(mode==0) take=1; /* single random cycle later */
    else take = (ri(2));
    if(cl==n) take=0; /* full cycle = swap rows, useless */
    if(mode==0){ continue; }
    if(take) for(int i=0;i<cl;i++) cols[nc++]=cy[i];
  }
  if(mode==0){
    /* pick one random cycle of length>=2 and <n */
    int found=-1;
    for(int i=0;i<n;i++) vis[i]=0;
    int cycstart[40],ncy=0;
    for(int s=0;s<n;s++){ if(!vis[s]){ int c=s,cl=0; while(!vis[c]){vis[c]=1;cl++;c=nxt[c];} if(cl>=2&&cl<n){cycstart[ncy++]=s;} } }
    if(ncy==0) return 0;
    int s=cycstart[ri(ncy)];
    int c=s; while(1){ cols[nc++]=c; c=nxt[c]; if(c==s) break; }
  }
  if(nc==0) return 0;
  /* old counts */
  int oldp=0;
  for(int s=0;s<n;s++){ if(s==r1||s==r2) continue; oldp+=cc[r1<s?r1:s][r1<s?s:r1]+cc[r1<s?r1:s][r1<s?s:r1]*0; }
  oldp=0;
  for(int s=0;s<n;s++){ if(s==r1||s==r2) continue; oldp += (r1<s?cc[r1][s]:cc[s][r1]); oldp += (r2<s?cc[r2][s]:cc[s][r2]); }
  oldp += (r1<r2?cc[r1][r2]:cc[r2][r1]);
  for(int i=0;i<nc;i++){ int c=cols[i]; unsigned char t=L[r1][c]; L[r1][c]=L[r2][c]; L[r2][c]=t; }
  int newp=0;
  for(int s=0;s<n;s++){ if(s==r1||s==r2) continue; newp += (r1<s?cc[r1][s]=twocyc(L[r1],L[s]):(cc[s][r1]=twocyc(L[s],L[r1]))); }
  for(int s=0;s<n;s++){ if(s==r1||s==r2) continue; newp += (r2<s?cc[r2][s]=twocyc(L[r2],L[s]):(cc[s][r2]=twocyc(L[s],L[r2]))); }
  int v=twocyc(L[r1],L[r2]); if(r1<r2) cc[r1][r2]=v; else cc[r2][r1]=v; newp+=v;
  long long d=newp-oldp;
  total+=d;
  return d;
}
static void undo_not_possible(void){}
/* random latin square via cyclic + random switches */
static void randlatin(int steps){
  cyclic();
  recompute_all();
  for(int i=0;i<steps;i++){
    int r1=ri(n),r2=ri(n); if(r1==r2) continue;
    if(r1>r2){int t=r1;r1=r2;r2=t;}
    domove(r1,r2,1);
  }
}
static void save(const char*path){
  FILE*f=fopen(path,"w");
  for(int r=0;r<n;r++){ for(int c=0;c<n;c++){ fprintf(f,"%d",L[r][c]); if(c<n-1) fputc(' ',f);} fputc('\n',f);} 
  fclose(f);
}
static void load(const char*path){
  FILE*f=fopen(path,"r"); if(!f){printf("no file\n");exit(1);} 
  for(int r=0;r<n;r++)for(int c=0;c<n;c++){ int v; if(fscanf(f,"%d",&v)!=1){printf("bad file\n");exit(1);} L[r][c]=(unsigned char)v; }
  fclose(f);
}

int main(int argc,char**argv){
  if(argc<8){ printf("usage: n seed init iters T0 T1 outfile [infile]\n"); return 1; }
  n=atoi(argv[1]); rs=(unsigned long long)atoi(argv[2])*2654435761ULL+12345; if(!rs)rs=1;
  int init=atoi(argv[3]); long long iters=atoll(argv[4]);
  double T0=atof(argv[5]),T1=atof(argv[6]); const char*out=argv[7];
  if(init==0) cyclic(); else if(init==1) dihedral(); else if(init==2) randlatin(20*n);
  else if(init==3) load(argv[8]);
  check_latin(); recompute_all();
  long long best=total; static unsigned char B[40][40]; memcpy(B,L,sizeof(L));
  if(best>0) save(out);
  double T=T0;
  double cool=pow(T1/T0,1.0/(double)iters);
  for(long long it=0; it<iters; it++){
    T*=cool;
    int r1=ri(n),r2=ri(n); if(r1==r2) continue; if(r1>r2){int t=r1;r1=r2;r2=t;}
    int mode = (ri(4)==0)?0:1;
    int oldc[40][40]; /* save for revert: only need rows r1,r2 */
    /* store old row pair counts */
    static int sv1[40],sv2[40],sv12;
    for(int s=0;s<n;s++){ if(s==r1||s==r2) continue; sv1[s]=(r1<s?cc[r1][s]:cc[s][r1]); sv2[s]=(r2<s?cc[r2][s]:cc[s][r2]); }
    sv12=(r1<r2?cc[r1][r2]:cc[r2][r1]);
    unsigned char row1[40],row2[40]; memcpy(row1,L[r1],n); memcpy(row2,L[r2],n);
    long long d=domove(r1,r2,mode);
    if(d<0){
      double p=exp((double)d/T);
      if((double)(rnd()%1000000)/1000000.0 >= p){
        /* revert */
        memcpy(L[r1],row1,n); memcpy(L[r2],row2,n);
        for(int s=0;s<n;s++){ if(s==r1||s==r2) continue; if(r1<s) cc[r1][s]=sv1[s]; else cc[s][r1]=sv1[s]; if(r2<s) cc[r2][s]=sv2[s]; else cc[s][r2]=sv2[s]; }
        if(r1<r2) cc[r1][r2]=sv12; else cc[r2][r1]=sv12;
        total-=d;
      }
    }
    if(total>best){ best=total; memcpy(B,L,sizeof(L)); save(out); }
  }
  printf("BEST %lld\n",best);
  return 0;
}
