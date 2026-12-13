#define main oldmain
#include "solver.c"
#undef main
int main(){
  rs=7; setup();
  int mx=0; for(int c=0;c<NC;c++) if(cellcnt[c]>mx)mx=cellcnt[c];
  printf("max cellcnt %d\n",mx);
  for(int i=0;i<NC;i++){occ[i]=0;cnt[i]=cellcnt[i];}
  int r=greedfill();
  printf("greedfill placed %d\n",r);
  char seen[NC]; memset(seen,0,sizeof(seen)); int dup=0;
  for(int i=0;i<r;i++)for(int j=0;j<7;j++){int c=plc[sol[i]][j]; if(seen[c])dup++; seen[c]=1;}
  printf("dup %d\n",dup);
  return 0;
}
