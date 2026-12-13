#define TEST 1
#include "fast.c"
static int scalar_energy(signed char*s){
    int E=0; for(int k=1;k<n;k++){int c=0;for(int i=0;i+k<n;i++)c+=s[i]*s[i+k];E+=c*c;} return E;
}
int main(){
    n=178; KPAD=((n-1+15)/16)*16;
    int d[MAXN];
    for(int trial=0;trial<200;trial++){
        signed char s[MAXN];
        for(int i=0;i<n;i++) s[i]=(xr()&1)?1:-1;
        setseq(s); computeC();
        int E=energy();
        if(E!=scalar_energy(s)){printf("E mismatch\n");return 1;}
        deltas(d);
        for(int i=0;i<n;i++){
            signed char t[MAXN]; memcpy(t,s,n); t[i]=-t[i];
            int E2=scalar_energy(t);
            if(E2-E!=d[i]){printf("delta mismatch i=%d %d %d\n",i,E2-E,d[i]);return 1;}
        }
        /* also check do_flip consistency */
        int j=rnd(n); do_flip(j); s[j]=-s[j];
        if(energy()!=scalar_energy(s)){printf("flip mismatch\n");return 1;}
    }
    printf("OK\n"); return 0;
}
