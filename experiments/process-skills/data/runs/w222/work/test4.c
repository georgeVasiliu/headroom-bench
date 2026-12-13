#define main orig_main
#include "labs2.c"
#undef main
static inline int delta_flip_dbg(int p){
  int len1 = n-1-p, len2 = p;
  int m = len1<len2?len1:len2;
  int s1 = dot(C16+1, a16+p+1, len1);
  int s2 = dot(C16+1, ra16+n-p, len2);
  int cr = dot(a16+p+1, ra16+n-p, m);
  int S=s1+s2;
  long long d = -4LL*a16[p]*S + 4LL*(n-1) + 8LL*cr;
  printf("p=%d len1=%d len2=%d m=%d s1=%d s2=%d cr=%d d=%lld\n",p,len1,len2,m,s1,s2,cr,d);
  return (int)d;
}
int main(){
  rs=12345;
  for(int i=0;i<n;i++) a16[i]=(rnd()&1)?1:-1;
  recompute_all();
  for(int p=0;p<3;p++){ delta_flip_dbg(p); printf("   inline d=%d\n", delta_flip(p)); }
  return 0;
}
