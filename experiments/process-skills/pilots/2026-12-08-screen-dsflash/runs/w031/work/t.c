#include <stdio.h>
#define K 16
int eN[K];
int main(){int t=0;for(int i=0;i<K;i++)for(int j=i+1;j<K;j++)for(int l=j+1;l<K;l++){for(int q=0;q<K;q++){if(eN[q]>=120)printf("OVER %d\n",q);eN[q]++;}t++;}printf("t=%d\n",t);for(int q=0;q<K;q++)printf("%d ",eN[q]);printf("\n");}
