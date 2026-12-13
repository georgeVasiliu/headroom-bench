#include "common.h"
int main(){
  // dihedral D_10: elements (i,eps) i in Z10, eps in Z2 ; (i,e)*(j,d) = (i + (-1)^e j, e^d)
  for(int i=0;i<10;i++)for(int e=0;e<2;e++)for(int j=0;j<10;j++)for(int d=0;d<2;d++){
    int gi = (e==0)? (i+j)%10 : ((i-j)%10+10)%10;
    int ge = e^d;
    L[2*i+e][2*j+d] = 2*gi+ge;
  }
  printf("valid=%d\n",valid());
  recompute_all();
  printf("total=%d\n",total);
  printL("/work/dih.txt");
  return 0;
}
