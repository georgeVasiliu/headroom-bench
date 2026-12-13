#define main opt3main
#include "opt3.c"
#undef main
int main(){
  for(int d=1;d<=N;d++){int Nd=N/d;for(int a=1;a<=Nd;a++)for(int b=1;b<=Nd;b++){int mx=a>b?a:b;Q[a*d][b*d]+=Nd-mx+1;}}
  int cur[MAXN];
  for(int trial=0;trial<20;trial++){
    for(int n=1;n<=N;n++) cur[n]=(xr()&1)?1:-1;
    int k=8; int idx[64]; int used[MAXN]; memset(used,0,sizeof(used));
    for(int i=0;i<k;i++){int n;do{n=1+rnd(N);}while(used[n]);used[n]=1;idx[i]=n;}
    int base[MAXN]; memcpy(base,cur,sizeof(int)*MAXN);
    recompute(cur); long long E0=energy(cur);
    /* brute force */
    long long bestv=E0;
    for(int m=0;m<(1<<k);m++){
      int t2[MAXN]; memcpy(t2,base,sizeof(int)*MAXN);
      for(int b=0;b<k;b++) if((m>>b)&1) t2[idx[b]]=-t2[idx[b]];
      recompute(t2); long long e=energy(t2); if(e<bestv) bestv=e;
    }
    long long gain=lns(cur,k,idx);
    recompute(cur); long long E1=energy(cur);
    printf("trial %d brute best %lld  lns gain %lld  E1 %lld  ok=%d\n",trial,bestv,gain,E1,(E0-E1==gain && E1==bestv));
  }
  return 0;
}
