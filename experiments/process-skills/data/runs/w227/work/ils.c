#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#include <math.h>
#define MX 24
int N;
int L[MX][MX],pos[MX][MX],pc[MX][MX];
long total;
static inline int mn(int a,int b){return a<b?a:b;}
static inline int mx(int a,int b){return a>b?a:b;}
int paircnt(int r1,int r2){
  int c=0;int*a=L[r1];int*b=L[r2];int*p=pos[r2];
  for(int c1=0;c1<N;c1++){int c2=p[a[c1]]; if(c2>c1&&a[c2]==b[c1])c++;}
  return c;
}
long refresh(int*rows,int k){
  static int mark[MX],list[MX];int nl=0;
  for(int i=0;i<N;i++)mark[i]=0;
  for(int i=0;i<k;i++)if(!mark[rows[i]]){mark[rows[i]]=1;list[nl++]=rows[i];}
  long delta=0;
  for(int i=0;i<nl;i++)for(int j=i+1;j<nl;j++){int a=mn(list[i],list[j]),b=mx(list[i],list[j]);int o=pc[a][b],nw=paircnt(a,b);pc[a][b]=nw;delta+=nw-o;}
  for(int i=0;i<nl;i++)for(int r=0;r<N;r++){if(mark[r])continue;int a=mn(list[i],r),b=mx(list[i],r);int o=pc[a][b],nw=paircnt(a,b);pc[a][b]=nw;delta+=nw-o;}
  total+=delta;return delta;
}
long row_swap(int r1,int r2,int*cols,int k){
  for(int i=0;i<k;i++){int c=cols[i];int t=L[r1][c];L[r1][c]=L[r2][c];L[r2][c]=t;pos[r1][L[r1][c]]=c;pos[r2][L[r2][c]]=c;}
  int rr[2]={r1,r2};return refresh(rr,2);
}
long col_swap(int c1,int c2,int*rs,int k){
  for(int i=0;i<k;i++){int r=rs[i];int t=L[r][c1];L[r][c1]=L[r][c2];L[r][c2]=t;pos[r][L[r][c1]]=c1;pos[r][L[r][c2]]=c2;}
  return refresh(rs,k);
}
void init_total(){total=0;for(int r=0;r<N;r++)for(int c=0;c<N;c++)pos[r][L[r][c]]=c;
  for(int a=0;a<N;a++)for(int b=a+1;b<N;b++){pc[a][b]=paircnt(a,b);total+=pc[a][b];}}
int dmul(int a,int b){
  int m=N/2;
  if(a<m&&b<m)return (a+b)%m;
  if(a<m)return m+((a+(b-m))%m);
  if(b<m)return m+(((a-m)-b+m*2)%m);
  return ((a-m)-(b-m)+m*2)%m;
}
int phi[MX],seen[MX];
int cyc_start[MX],cyc_len[MX],cyc_buf[MX];
int build_cycles(int r1,int r2){
  for(int c=0;c<N;c++)phi[c]=pos[r2][L[r1][c]];
  for(int c=0;c<N;c++)seen[c]=0;
  int nc=0,off=0;
  for(int s=0;s<N;s++)if(!seen[s]){int c=s;int len=0;while(!seen[c]){seen[c]=1;cyc_buf[off+len]=c;len++;c=phi[c];}
    cyc_start[nc]=off;cyc_len[nc]=len;off+=len;nc++;}
  return nc;
}
int cphi[MX],cseen[MX];
int ccyc_start[MX],ccyc_len[MX],ccyc_buf[MX];
int build_ccycles(int c1,int c2){
  int inv[MX];
  for(int r=0;r<N;r++)inv[L[r][c2]]=r;
  for(int r=0;r<N;r++)cphi[r]=inv[L[r][c1]];
  for(int r=0;r<N;r++)cseen[r]=0;
  int nc=0,off=0;
  for(int s=0;s<N;s++)if(!cseen[s]){int r=s;int len=0;while(!cseen[r]){cseen[r]=1;ccyc_buf[off+len]=r;len++;r=cphi[r];}
    ccyc_start[nc]=off;ccyc_len[nc]=len;off+=len;nc++;}
  return nc;
}
int bestL[MX][MX];long besttot=-1;
void save_best(){memcpy(bestL,L,sizeof L);besttot=total;}
void write_file(const char*fn){
  FILE*f=fopen(fn,"w");
  for(int r=0;r<N;r++){for(int c=0;c<N;c++)fprintf(f,c?" %d":"%d",bestL[r][c]);fprintf(f,"\n");}
  fclose(f);
}
void load_best(){memcpy(L,bestL,sizeof L);init_total();}
unsigned long rng=88172645463325252UL;
static inline unsigned long xr(){rng^=rng<<13;rng^=rng>>7;rng^=rng<<17;return rng;}
void climb(double tlim,clock_t t0){
  int improved=1;
  while(improved){
    improved=0;
    for(int r1=0;r1<N;r1++)for(int r2=r1+1;r2<N;r2++){
      int nc=build_cycles(r1,r2);
      for(int ci=0;ci<nc;ci++){int st=cyc_start[ci],len=cyc_len[ci];
        long d=row_swap(r1,r2,cyc_buf+st,len);
        if(d>0)improved=1; else row_swap(r1,r2,cyc_buf+st,len);}
    }
    for(int c1=0;c1<N;c1++)for(int c2=c1+1;c2<N;c2++){
      int nc=build_ccycles(c1,c2);
      for(int ci=0;ci<nc;ci++){int st=ccyc_start[ci],len=ccyc_len[ci];
        long d=col_swap(c1,c2,ccyc_buf+st,len);
        if(d>0)improved=1; else col_swap(c1,c2,ccyc_buf+st,len);}
    }
    if(((double)(clock()-t0))/CLOCKS_PER_SEC>tlim)return;
  }
}
int main(int argc,char**argv){
  N=atoi(argv[1]);
  double tl=argc>2?atof(argv[2]):10.0;
  if(argc>3)rng=strtoul(argv[3],0,10)*2654435761UL+12345;
  const char*out=argc>4?argv[4]:"/work/best.txt";
  for(int r=0;r<N;r++)for(int c=0;c<N;c++)L[r][c]=dmul(r,c);
  init_total();save_best();
  clock_t t0=clock();
  long cur=total;
  while(1){
    climb(tl,t0);
    if(total>besttot){save_best();write_file(out);printf("best %ld\n",besttot);fflush(stdout);}
    if(((double)(clock()-t0))/CLOCKS_PER_SEC>tl){write_file(out);printf("done best=%ld\n",besttot);return 0;}
    if(total>=cur){cur=total;} else {load_best();cur=total;}
    /* kick: several random moves, biased to larger cycles */
    int k=2+xr()%5;
    for(int i=0;i<k;i++){
      if(xr()&1){int r1=xr()%N,r2=xr()%N;if(r1==r2)r2=(r2+1)%N;int nc=build_cycles(r1,r2);int ci=xr()%nc;row_swap(r1,r2,cyc_buf+cyc_start[ci],cyc_len[ci]);}
      else{int c1=xr()%N,c2=xr()%N;if(c1==c2)c2=(c2+1)%N;int nc=build_ccycles(c1,c2);int ci=xr()%nc;col_swap(c1,c2,ccyc_buf+ccyc_start[ci],ccyc_len[ci]);}
    }
    if(((double)(clock()-t0))/CLOCKS_PER_SEC>tl){write_file(out);printf("done best=%ld\n",besttot);return 0;}
  }
}
