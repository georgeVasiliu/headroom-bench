#define main orig_main
#include "labs2.c"
#undef main
int main(){
  rs=12345;
  for(int i=0;i<n;i++) a16[i]=(rnd()&1)?1:-1;
  recompute_all();
  int p=1;
  int len1=n-1-p, len2=p, m=len1<len2?len1:len2;
  int s1=dot(C16+1,a16+p+1,len1);
  int s2=dot(C16+1,ra16+n-p,len2);
  int cr=dot(a16+p+1,ra16+n-p,m);
  // scalar
  long long S=0,Q=0;
  for(int k=1;k<n;k++){ int s=0; if(p+k<n)s+=a16[p+k]; if(p-k>=0)s+=a16[p-k]; S+=(long long)C16[k]*s; Q+=(long long)s*s; }
  printf("s1=%d s2=%d cr=%d | S=%lld Q=%lld\n",s1,s2,cr,S,Q);
  long long d = -4LL*a16[p]*S + 4LL*Q;
  printf("d_formula=%lld\n",d);
  return 0;
}
