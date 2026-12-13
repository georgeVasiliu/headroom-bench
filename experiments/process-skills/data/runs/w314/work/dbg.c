#define main oldmain
#include "inter.c"
#undef main
int valid(void){
  for(int r=0;r<n;r++){ int seen[24]={0}; for(int c=0;c<n;c++){ int v=L[r][c]; if(v<0||v>=n||seen[v]) return 0; seen[v]=1;} }
  for(int c=0;c<n;c++){ int seen[24]={0}; for(int r=0;r<n;r++){ int v=L[r][c]; if(v<0||v>=n||seen[v]) return 0; seen[v]=1;} }
  for(int r=0;r<n;r++) for(int s=0;s<n;s++) if(posr[r][s]<0) return 0;
  return 1;
}
int main(int argc,char**argv){
  n=20; rs=12345; for(int i=0;i<20;i++) rnd64();
  init_dihedral();
  printf("start valid=%d cnt=%ld\n",valid(),cnt_all());
  for(int type=0;type<3;type++){
    init_dihedral();
    int bad=0;
    for(int it=0;it<20000;it++){
      int a=rndint(n),b=rndint(n); if(a==b){it--;continue;}
      apply_move(type,a,b,rndint(n));
      if(!valid()){ bad++; printf("type %d broke at it %d (a=%d b=%d)\n",type,it,a,b); break;}
    }
    printf("type %d done bad=%d\n",type,bad);
  }
  return 0;
}
