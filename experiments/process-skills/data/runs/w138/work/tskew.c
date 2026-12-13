#define TEST 1
#include "skew.c"
int main(){
    n=13;c=6;int nf=c+1;
    int d;
    for(int trial=0;trial<100;trial++){
        signed char h[MAXN]; for(int i=0;i<nf;i++) h[i]=(xr()&1)?1:-1;
        build_from_half(h); computeC();
        int E=energy();
        /* check odd correlations zero */
        for(int k=1;k<n;k+=2) if(C[k]!=0){printf("odd C nonzero k=%d\n",k);return 1;}
        for(int p=0;p<nf;p++){
            int dd=delta_move(p);
            signed char save[MAXN]; int Cs[MAXN]; memcpy(save,a,n); memcpy(Cs,C,sizeof(int)*n);
            apply_move(p);
            int E2=energy();
            if(E2-E!=dd){printf("delta mismatch p=%d %d vs %d\n",p,E2-E,dd);return 1;}
            memcpy(a,save,n); memcpy(C,Cs,sizeof(int)*n);
        }
    }
    printf("OK\n");return 0;
}
