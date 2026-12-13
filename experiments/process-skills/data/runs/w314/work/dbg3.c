#define main oldmain
#include "inter.c"
#undef main
int checkrow(int r){ int seen[24]={0}; for(int c=0;c<n;c++){int v=L[r][c]; if(v<0||v>=n||seen[v]) return 0; seen[v]=1;} return 1;}
int checkcol(int c){ int seen[24]={0}; for(int r=0;r<n;r++){int v=L[r][c]; if(v<0||v>=n||seen[v]) return 0; seen[v]=1;} return 1;}
int main(void){
  n=20;
  for(int a=0;a<20;a++) for(int b=a+1;b<20;b++) for(int c0=0;c0<20;c0++){
    init_dihedral();
    apply_move(0,a,b,c0);
    int ok=1; for(int r=0;r<20;r++) if(!checkrow(r)) ok=0;
    for(int c=0;c<20;c++) if(!checkcol(c)) ok=0;
    if(!ok){ printf("BAD a=%d b=%d c0=%d k=%d\n",a,b,c0,lastk); return 0; }
  }
  printf("all type0 ok\n");
  return 0;
}
