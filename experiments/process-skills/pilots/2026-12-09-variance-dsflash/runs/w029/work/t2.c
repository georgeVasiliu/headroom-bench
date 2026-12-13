#define main main_orig
#include "ls.c"
#undef main
int main(){
    rs=999;
    for(int i=0;i<10;i++)for(int f=0;f<2;f++){int r=i*2+f;
      for(int j=0;j<10;j++)for(int g=0;g<2;g++){int c=j*2+g;int nj=f?((10-j)%10):j;A[r][c]=((i+nj)%10)*2+(f^g);}}
    int cur=scoreall(); printf("init %d\n",cur);
    int acc=0,hist[64]={0};
    for(int it=0;it<200000;it++){
        int d; applymove(&d);
        if(d>-1000){ cur+=d; acc++; if(d>-30&&d<30)hist[d+30]++; }
        if(it%1000==999){ int s=scoreall(); if(s!=cur){printf("MISMATCH it=%d cur=%d real=%d\n",it,cur,s); return 1;} }
    }
    printf("ok acc=%d cur=%d\n",acc,cur);
    for(int i=0;i<64;i++) if(hist[i]) printf("delta %d : %d\n",i-30,hist[i]);
    return 0;
}
