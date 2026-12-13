#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <math.h>

#define NX 7
#define NY 8
#define NZ 9
#define NP 56

int px[NP], py[NP];
int t[NP+1], dir[NP];
int amask[NP], alen[NP];
int pa[300], pb[300], npairs=0;

static uint64_t rs=12345;
static inline uint64_t rnd(){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline int rndi(int n){ return (int)(rnd()%(uint64_t)n); }

void buildGrid(){
  int k=0;
  for(int y=0;y<NY;y++){
    if(y%2==0){ for(int x=0;x<NX;x++){ px[k]=x; py[k]=y; k++; } }
    else { for(int x=NX-1;x>=0;x--){ px[k]=x; py[k]=y; k++; } }
  }
  for(int i=0;i<NP;i++)for(int j=i+1;j<NP;j++){
    int dx=abs(px[i]-px[j]), dy=abs(py[i]-py[j]);
    dx = dx<NX-dx?dx:NX-dx; dy = dy<NY-dy?dy:NY-dy;
    if(dx+dy==1){ pa[npairs]=i; pb[npairs]=j; npairs++; }
  }
}

void buildArc(int i){
  int a=t[i];
  int L = dir[i]==0 ? (((t[i+1]-a+9)%9)+1) : (((a-t[i+1]+9)%9)+1);
  int mask=0;
  for(int q=0;q<L;q++){ int z = dir[i]==0 ? ((a+q)%9) : ((a-q+18)%9); mask |= 1<<z; }
  amask[i]=mask; alen[i]=L;
}

/* cost contribution of pairs touching index range [lo,hi] and invalid arcs in range */
long long localCost(int lo,int hi){
  long long c=0;
  for(int i=lo;i<=hi;i++) if(alen[i]>8) c+=500;
  for(int p=0;p<npairs;p++){
    int i=pa[p], j=pb[p];
    if(j==i+1) continue;
    if((i>=lo&&i<=hi)||(j>=lo&&j<=hi)){ if(amask[i]&amask[j]) c+=500; }
  }
  for(int i=lo;i<=hi;i++) c-=alen[i];
  return c;
}

int main(int argc,char**argv){
  long long iters = argc>1?atoll(argv[1]):1000000;
  if(argc>2) rs=strtoull(argv[2],0,10)*2654435761ULL+7;
  int verbose = argc>3?atoi(argv[3]):1;
  buildGrid();
  for(int i=0;i<=NP;i++) t[i]=rndi(9);
  for(int i=0;i<NP;i++) dir[i]=rndi(2);
  for(int i=0;i<NP;i++) buildArc(i);
  int bestValid=-1, bt[NP+1], bdir[NP];
  double T0=6.0;
  for(long long it=0; it<iters; it++){
    double Temp = T0*(1.0-(double)it/(double)iters)+0.2;
    int mv=rndi(100);
    int lo,hi;
    int oldt[NP+1], olddir[NP], oldmask[NP], oldlen[NP];
    if(mv<70){
      int i=rndi(NP+1);
      int nv=rndi(9);
      if(nv==t[i]) continue;
      lo = i-1; if(lo<0) lo=0; hi = i<NP?i:NP-1;
      memcpy(oldt+lo,t+lo,sizeof(int)*(hi-lo+2));
      for(int q=lo;q<=hi;q++){ oldmask[q]=amask[q]; oldlen[q]=alen[q]; }
      long long c0=localCost(lo,hi);
      t[i]=nv;
      for(int q=lo;q<=hi;q++) buildArc(q);
      long long c1=localCost(lo,hi);
      long long dE=c1-c0;
      if(dE<=0 || (double)(rnd()%1000000)/1e6 < exp(-(double)dE/Temp)){ }
      else { memcpy(t+lo,oldt+lo,sizeof(int)*(hi-lo+2));
             for(int q=lo;q<=hi;q++){ amask[q]=oldmask[q]; alen[q]=oldlen[q]; } }
    } else if(mv<90){
      int i=rndi(NP);
      lo=i; hi=i;
      oldmask[i]=amask[i]; oldlen[i]=alen[i];
      long long c0=localCost(lo,hi);
      dir[i]^=1; buildArc(i);
      long long c1=localCost(lo,hi);
      long long dE=c1-c0;
      if(dE<=0 || (double)(rnd()%1000000)/1e6 < exp(-(double)dE/Temp)){ }
      else { dir[i]^=1; amask[i]=oldmask[i]; alen[i]=oldlen[i]; }
    } else {
      int i=rndi(NP+1), j=rndi(NP+1);
      if(i>j){int z=i;i=j;j=z;}
      int delta=1+rndi(8);
      lo=i-1; if(lo<0)lo=0; hi=j<NP?j:NP-1;
      memcpy(oldt+lo,t+lo,sizeof(int)*(hi-lo+2));
      for(int q=lo;q<=hi;q++){ oldmask[q]=amask[q]; oldlen[q]=alen[q]; }
      long long c0=localCost(lo,hi);
      for(int q=i;q<=j;q++) t[q]=(t[q]+delta)%9;
      for(int q=lo;q<=hi;q++) buildArc(q);
      long long c1=localCost(lo,hi);
      long long dE=c1-c0;
      if(dE<=0 || (double)(rnd()%1000000)/1e6 < exp(-(double)dE/Temp)){ }
      else { memcpy(t+lo,oldt+lo,sizeof(int)*(hi-lo+2));
             for(int q=lo;q<=hi;q++){ amask[q]=oldmask[q]; alen[q]=oldlen[q]; } }
    }
    /* evaluate global validity occasionally */
    if((it&1023)==0){
      int bad=0; long long tot=0;
      for(int i=0;i<NP;i++){ if(alen[i]>8) bad++; tot+=alen[i]; }
      for(int p=0;p<npairs;p++){ int i=pa[p],j=pb[p]; if(j==i+1)continue; if(amask[i]&amask[j]) bad++; }
      if(bad==0 && tot>bestValid){
        bestValid=(int)tot; memcpy(bt,t,sizeof(t)); memcpy(bdir,dir,sizeof(dir));
        if(verbose) printf("it %lld valid %d\n",it,bestValid), fflush(stdout);
      }
    }
  }
  FILE*f=fopen("arcbest.txt","w");
  fprintf(f,"%d\n",bestValid);
  for(int i=0;i<=NP;i++) fprintf(f,"%d ",bt[i]);
  fprintf(f,"\n");
  for(int i=0;i<NP;i++) fprintf(f,"%d ",bdir[i]);
  fprintf(f,"\n");
  for(int i=0;i<NP;i++) fprintf(f,"%d %d\n",px[i],py[i]);
  fclose(f);
  return 0;
}
