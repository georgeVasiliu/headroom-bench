#include <stdio.h>
#include <string.h>
int main(){
  int n=178,m=89; short a[178];
  unsigned long long rs=12345;
  for(int i=0;i<m;i++){rs^=rs<<13;rs^=rs>>7;rs^=rs<<17; a[i]=(rs&1)?1:-1;}
  for(int j=m;j<n;j++){int sgn=((j-m+1)&1)?-1:1; a[j]=sgn*a[n-1-j];}
  for(int k=1;k<n;k++){int c=0;for(int i=0;i+k<n;i++)c+=a[i]*a[i+k]; if(k<10||k%2==0) if(k<=8) printf("C_%d=%d\n",k,c);}
  /* check all even */
  int bad=0; for(int k=2;k<n;k+=2){int c=0;for(int i=0;i+k<n;i++)c+=a[i]*a[i+k]; if(c)bad++;}
  printf("even-nonzero=%d\n",bad);
  return 0;
}
