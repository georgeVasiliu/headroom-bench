#define main main_orig
#include "ls.c"
#undef main
int main(){
    rs=999;
    for(int i=0;i<10;i++)for(int f=0;f<2;f++){int r=i*2+f;
      for(int j=0;j<10;j++)for(int g=0;g<2;g++){int c=j*2+g;int nj=f?((10-j)%10):j;A[r][c]=((i+nj)%10)*2+(f^g);}}
    int cur=scoreall();
    double T=1.0;
    long acc=0,rej=0;
    for(int it=0;it<200000;it++){
        int d; applymove(&d);
        if(d>-1000 && (d>=0 || (rnd()%1000000) < (unsigned long long)(1000000.0*exp(d/T)))){ cur+=d; acc++; }
        else { undomove(); rej++; }
        if(it%20000==19999) printf("it %d cur %d acc %ld\n",it,cur,acc);
    }
    printf("real %d\n",scoreall());
    return 0;
}
