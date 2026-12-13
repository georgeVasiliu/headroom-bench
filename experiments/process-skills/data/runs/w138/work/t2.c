#define TEST 1
#include "skew.c"
int main(){
    n=13;c=6;int nf=c+1;
    /* Barker13: + + + + + - - + + - + - + */
    signed char h[MAXN];
    signed char b13[13]={1,1,1,1,1,-1,-1,1,1,-1,1,-1,1};
    for(int i=0;i<=c;i++) h[i]=b13[c-i];
    build_from_half(h); computeC();
    printf("E=%d\n",energy());
    for(int k=1;k<n;k++) printf("C[%d]=%d ",k,C[k]); printf("\n");
    /* brute force over 128 */
    int best=1<<30;
    for(int mask=0;mask<(1<<nf);mask++){
        for(int i=0;i<nf;i++) h[i]=(mask>>i&1)?1:-1;
        build_from_half(h); computeC();
        int E=energy(); if(E<best) best=E;
    }
    printf("brute min E=%d\n",best);
    return 0;
}
