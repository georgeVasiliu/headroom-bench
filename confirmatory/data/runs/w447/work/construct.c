#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#define MAXN 128
static int A,B,n;
static int adj2[MAXN][4];
static int in2[MAXN],cnt2[MAXN],p2[MAXN],bp2[MAXN],best2,freec,m2;
static unsigned long long rs=88172645463325252ULL;
static inline unsigned long long rnd(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static double tlim; static clock_t t0; static int stopped;

static void add2(int w){ p2[m2++]=w; in2[w]=1; freec--;
  for(int k=0;k<4;k++){ int u=adj2[w][k]; cnt2[u]++; if(cnt2[u]==1 && !in2[u]) freec--; } }
static void rem2(void){ m2--; int v=p2[m2]; in2[v]=0; freec++;
  for(int k=0;k<4;k++){ int u=adj2[v][k]; cnt2[u]--; if(cnt2[u]==0 && !in2[u]) freec++; } }

static void dfs2(void){
  if(m2+freec+1<=best2) return;
  if(((m2)&7)==0 && (double)(clock()-t0)/CLOCKS_PER_SEC>tlim){ stopped=1; return; }
  if(m2>best2){ best2=m2; memcpy(bp2,p2,sizeof(int)*m2); }
  int head=p2[m2-1], cl[4],key[4],nc=0;
  for(int k=0;k<4;k++){ int w=adj2[head][k]; if(!in2[w]&&cnt2[w]==1) cl[nc++]=w; }
  if(!nc) return;
  for(int i=0;i<nc;i++){ int w=cl[i],dg=0;
    for(int k=0;k<4;k++){ int u=adj2[w][k]; if(!in2[u]&&cnt2[u]==0) dg++; }
    key[i]=dg; }
  for(int i=nc-1;i>0;i--){ int j=(int)(rnd()%(unsigned)(i+1)); int t=cl[i];cl[i]=cl[j];cl[j]=t; t=key[i];key[i]=key[j];key[j]=t; }
  for(int i=1;i<nc;i++){ int c=cl[i],kk=key[i],j=i-1; while(j>=0&&key[j]>kk){cl[j+1]=cl[j];key[j+1]=key[j];j--;} cl[j+1]=c;key[j+1]=kk; }
  for(int i=0;i<nc;i++){ add2(cl[i]); dfs2(); rem2(); if(stopped) return; }
}

static int search2d(int a,int b,double tl){
  A=a;B=b;n=a*b;
  for(int i=0;i<n;i++){
    int x=i%b,y=i/b,c=0;
    adj2[i][c++]=x+((y+1)%a)*b;
    adj2[i][c++]=x+((y+a-1)%a)*b;
    adj2[i][c++]=(x+1)%b+y*b;
    adj2[i][c++]=(x+b-1)%b+y*b;
  }
  memset(in2,0,sizeof(in2)); memset(cnt2,0,sizeof(cnt2));
  best2=0; m2=0; freec=n; tlim=tl; t0=clock(); stopped=0;
  for(int s=0;s<n && !stopped;s++){
    memset(in2,0,sizeof(in2)); memset(cnt2,0,sizeof(cnt2));
    m2=0; freec=n;
    add2(s); dfs2(); rem2();
  }
  return best2;
}

static int idx3(int x,int y,int z){ return x+7*(y+8*z); }

/* build 3D path from cell path: d=line direction, j,k = other coords (in increasing order) */
static int build(int d,int j,int k,int cj,int ck,int L,int*out){
  int m=0;
  for(int i=0;i<best2;i++){
    int u=bp2[i]%ck, v=bp2[i]/ck;   /* cell (v,u) = (coord j, coord k) */
    int mi=((-(2*i))%L+L)%L;
    for(int t=1;t<L;t++){
      int z=(mi+t)%L;
      int co[3]; co[d]=z; co[j]=v; co[k]=u;
      out[m++]=idx3(co[0],co[1],co[2]);
    }
  }
  return m;
}

static int check(const int*P,int m){
  static int pos[504];
  for(int i=0;i<504;i++) pos[i]=-1;
  for(int i=0;i<m;i++){ if(pos[P[i]]>=0) return 0; pos[P[i]]=i; }
  for(int i=0;i<m;i++){
    int x=P[i]%7,y=(P[i]/7)%8,z=P[i]/56;
    int nb[6]; int c=0;
    nb[c++]=idx3((x+1)%7,y,z); nb[c++]=idx3((x+6)%7,y,z);
    nb[c++]=idx3(x,(y+1)%8,z); nb[c++]=idx3(x,(y+7)%8,z);
    nb[c++]=idx3(x,y,(z+1)%9); nb[c++]=idx3(x,y,(z+8)%9);
    int ok=0;
    for(int t=0;t<6;t++){ int w=nb[t]; if(i+1<m && w==P[i+1]) ok=1; if(pos[w]>=0 && abs(pos[w]-i)!=1) return 0; }
    if(i+1<m && !ok) return 0;
  }
  return 1;
}

int main(int argc,char**argv){
  double tl=argc>1?atof(argv[1]):3.0;
  int bestlen=0; static int bestP[504]; static int out[504];
  int opts[3][5]={{0,1,2,8,9},{1,0,2,7,9},{2,0,1,7,8}}; /* d,j,k,cj,ck */
  int Ls[3]={7,8,9};
  for(int o=0;o<3;o++){
    int d=opts[o][0],j=opts[o][1],k=opts[o][2],cj=opts[o][3],ck=opts[o][4],L=Ls[d];
    int bl=search2d(cj,ck,tl);
    int m=build(d,j,k,cj,ck,L,out);
    int ok=check(out,m);
    printf("opt d=%d cells %dx%d cellsnake %d -> 3D %d valid %d\n",d,cj,ck,bl,m,ok);
    if(ok && m>bestlen){ bestlen=m; memcpy(bestP,out,sizeof(int)*m); }
  }
  FILE*f=fopen("constructed.txt","w");
  for(int i=0;i<bestlen;i++){ int v=bestP[i]; fprintf(f,"%d %d %d\n",v%7,(v/7)%8,v/56); }
  fclose(f);
  printf("best constructed %d\n",bestlen);
  return 0;
}
