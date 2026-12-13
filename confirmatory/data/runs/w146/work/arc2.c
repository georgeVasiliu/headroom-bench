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
/* partners: for each position, list of (other, type) type=1 consecutive, 0 non-consecutive */
int pn[NP][6], pt[NP][6], pdeg[NP];

int amask[NP], alen[NP], astart[NP];

static uint64_t rs=12345;
static inline uint64_t rnd(){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline int rndi(int n){ return (int)(rnd()%(uint64_t)n); }

/* options */
int ostart[72], olen[72], omask[72], oend1[72], oend2[72];
int nopt=0;

void buildOpts(){
  for(int s=0;s<9;s++)for(int l=1;l<=8;l++){
    int m=0; for(int q=0;q<l;q++) m|=1<<((s+q)%9);
    ostart[nopt]=s; olen[nopt]=l; omask[nopt]=m;
    oend1[nopt]=s; oend2[nopt]=(s+l-1)%9; nopt++;
  }
}

void buildGrid(){
  int k=0;
  for(int y=0;y<NY;y++){
    if(y%2==0){ for(int x=0;x<NX;x++){ px[k]=x; py[k]=y; k++; } }
    else { for(int x=NX-1;x>=0;x--){ px[k]=x; py[k]=y; k++; } }
  }
  for(int i=0;i<NP;i++) pdeg[i]=0;
  for(int i=0;i<NP;i++)for(int j=0;j<NP;j++){
    if(i==j) continue;
    int dx=abs(px[i]-px[j]), dy=abs(py[i]-py[j]);
    dx = dx<NX-dx?dx:NX-dx; dy = dy<NY-dy?dy:NY-dy;
    if(dx+dy==1){
      int t = (j==i+1||j==i-1)?1:0;
      pn[i][pdeg[i]]=j; pt[i][pdeg[i]]=t; pdeg[i]++;
    }
  }
}

/* check constraint between i (candidate opt o) and j (current) */
static inline int bad(int om, int oe1, int oe2, int j, int type){
  int inter = om & amask[j];
  if(type==1){
    if(!inter) return 1;
    if(inter & (inter-1)) return 1;      /* more than one shared */
    int z = __builtin_ctz(inter);
    if(!( (z==oe1)||(z==oe2) )) return 1;
    if(!( (z==astart[j])||(z==(astart[j]+alen[j]-1)%9) )) return 1;
    return 0;
  } else {
    return inter!=0;
  }
}

int totalViol(){
  int v=0;
  for(int i=0;i<NP;i++)for(int k=0;k<pdeg[i];k++){
    int j=pn[i][k]; if(j<i) continue;
    int inter=amask[i]&amask[j];
    if(pt[i][k]==1){
      if(!inter||(inter&(inter-1))) v++;
      else { int z=__builtin_ctz(inter);
        if(!((z==astart[i])||(z==(astart[i]+alen[i]-1)%9))) v++;
        else if(!((z==astart[j])||(z==(astart[j]+alen[j]-1)%9))) v++;
      }
    } else if(inter) v++;
  }
  return v;
}

int main(int argc,char**argv){
  int restarts = argc>1?atoi(argv[1]):100;
  long long iters = argc>2?atoll(argv[2]):2000000;
  if(argc>3) rs=strtoull(argv[3],0,10)*2654435761ULL+7;
  buildOpts(); buildGrid();
  int bestSum=-1, bstart[NP], blen[NP];
  for(int r=0;r<restarts;r++){
    for(int i=0;i<NP;i++){ int o=rndi(nopt); amask[i]=omask[o]; alen[i]=olen[o]; astart[i]=ostart[o]; }
    int viol=totalViol();
    long long it=0;
    while(viol>0 && it<iters){
      it++;
      /* pick a violated pair */
      int bi=-1,bj=-1;
      for(int tries=0;tries<200;tries++){
        int i=rndi(NP);
        for(int k=0;k<pdeg[i];k++){
          int j=pn[i][k]; if(j<i) continue;
          int inter=amask[i]&amask[j];
          int isbad=0;
          if(pt[i][k]==1){ if(!inter||(inter&(inter-1))) isbad=1; else { int z=__builtin_ctz(inter);
              if(!((z==astart[i])||(z==(astart[i]+alen[i]-1)%9))) isbad=1;
              else if(!((z==astart[j])||(z==(astart[j]+alen[j]-1)%9))) isbad=1; } }
          else if(inter) isbad=1;
          if(isbad){ bi=i; bj=j; break; }
        }
        if(bi>=0) break;
      }
      if(bi<0) break;
      int target = rndi(2)? bi: bj;
      int other = (target==bi)? bj: bi;
      int type = (other==target+1||other==target-1)?1:0;
      /* evaluate all options for target: minimize (violations with partners, -len tiebreak) */
      int bestc=1000, besto=-1, bestn=0;
      for(int o=0;o<nopt;o++){
        int c=0;
        for(int k=0;k<pdeg[target];k++){
          int j=pn[target][k];
          int t2 = (j==other)?type:pt[target][k];
          if(bad(omask[o],oend1[o],oend2[o],j,t2)) c++;
        }
        if(c<bestc || (c==bestc && rndi(bestn+1)==0)){ bestc=c; besto=o; bestn++; }
      }
      amask[target]=omask[besto]; alen[target]=olen[besto]; astart[target]=ostart[besto];
      viol=totalViol();
    }
    if(viol==0){
      /* hill climb to increase sum */
      int improved=1;
      while(improved){
        improved=0;
        for(int i=0;i<NP;i++){
          for(int o=0;o<nopt;o++){
            if(olen[o]<=alen[i]) continue;
            int c=0;
            for(int k=0;k<pdeg[i];k++){ int j=pn[i][k]; if(bad(omask[o],oend1[o],oend2[o],j,pt[i][k])) c++; }
            if(c==0){ amask[i]=omask[o]; alen[i]=olen[o]; astart[i]=ostart[o]; improved=1; break; }
          }
        }
      }
      int sum=0; for(int i=0;i<NP;i++) sum+=alen[i];
      if(sum>bestSum){ bestSum=sum; memcpy(bstart,astart,sizeof(astart)); memcpy(blen,alen,sizeof(alen));
        printf("restart %d sum %d\n",r,bestSum); fflush(stdout); }
    }
  }
  FILE*f=fopen("arcbest.txt","w");
  fprintf(f,"%d\n",bestSum);
  for(int i=0;i<NP;i++) fprintf(f,"%d %d %d %d\n",px[i],py[i],bstart[i],blen[i]);
  fclose(f);
  return 0;
}
