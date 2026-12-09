#include "core.h"
int main(void){
  int it,i,j;
  rs=12345;
  clear_graph();
  for(it=0;it<60000;it++){
    int a=rndi(N), b=rndi(N); if(a==b) continue;
    if(rndi(3)){ if(can_add(a,b)){ add_edge(a,b); if(!fullcheck()){printf("bad add %d %d it %d\n",a,b,it);return 1;} } }
    else if(ne>0){ int idx=rndi(ne); int x=eu[idx],y=ev[idx]; del_edge(idx); if(!fullcheck()){printf("bad del %d %d it %d\n",x,y,it);return 1;} }
  }
  printf("ok ne=%d\n",ne);
  return 0;
}
