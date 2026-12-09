#define main main_orig
#include "ls.c"
#undef main
int main(){
    rs=999;
    for(int i=0;i<10;i++)for(int f=0;f<2;f++){int r=i*2+f;
      for(int j=0;j<10;j++)for(int g=0;g<2;g++){int c=j*2+g;int nj=f?((10-j)%10):j;A[r][c]=((i+nj)%10)*2+(f^g);}}
    int cur=scoreall();
    for(int it=0;it<12;it++){
        int d=777; applymove(&d);
        printf("it %d d=%d lastk=%d lastr1=%d lastr2=%d\n",it,d,lastk,lastr1,lastr2);
        if(d>-1000 && d>=0) cur+=d; else undomove();
    }
    printf("cur=%d real=%d\n",cur,scoreall());
    return 0;
}
