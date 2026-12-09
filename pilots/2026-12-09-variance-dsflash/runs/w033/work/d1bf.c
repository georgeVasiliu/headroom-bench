#include <stdio.h>
#define N 23
int main(){
  int tri[3000][3]; int nt=0;
  for(int i=0;i<N;i++)for(int d=1;d<N;d++){int j=i+d,k=i+3*d; if(k<N){tri[nt][0]=i;tri[nt][1]=j;tri[nt][2]=k;nt++;}}
  int best=0;
  unsigned int lim=1u<<N;
  for(unsigned int m=0;m<lim;m++){
    int bad=0;
    for(int t=0;t<nt;t++){
      unsigned int mm=(1u<<tri[t][0])|(1u<<tri[t][1])|(1u<<tri[t][2]);
      if((m&mm)==mm){bad=1;break;}
    }
    if(!bad){int c=__builtin_popcount(m); if(c>best)best=c;}
  }
  printf("bruteforce max1d=%d\n",best);
}
