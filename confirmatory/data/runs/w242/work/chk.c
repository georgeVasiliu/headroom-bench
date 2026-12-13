#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#define NX 7
#define NY 8
#define NZ 9
#define N 504
int nb[N][6]; unsigned char inS[N]; int cnt[N]; int path[N],pos[N],m;
static inline int idx(int x,int y,int z){ return (x*NY+y)*NZ+z; }
void build(void){ for(int x=0;x<NX;x++)for(int y=0;y<NY;y++)for(int z=0;z<NZ;z++){
    int v=idx(x,y,z),k=0;
    nb[v][k++]=idx((x+1)%NX,y,z); nb[v][k++]=idx((x+NX-1)%NX,y,z);
    nb[v][k++]=idx(x,(y+1)%NY,z); nb[v][k++]=idx(x,(y+NY-1)%NY,z);
    nb[v][k++]=idx(x,y,(z+1)%NZ); nb[v][k++]=idx(x,y,(z+NZ-1)%NZ);} }
int check(const char*where){
  /* recompute */
  int c2[N]; memset(c2,0,sizeof(c2));
  for(int i=0;i<m;i++) for(int j=0;j<6;j++) c2[nb[path[i]][j]]++;
  for(int v=0;v<N;v++){ if(c2[v]!=cnt[v]){ printf("%s: cnt mismatch at v=%d cnt=%d real=%d m=%d\n",where,v,cnt[v],c2[v],m); return 1;} }
  for(int i=0;i<m;i++){ if(!inS[path[i]]){printf("%s: path[%d] not inS\n",where,i);return 1;} if(pos[path[i]]!=i){printf("%s: pos mismatch\n",where);return 1;} }
  for(int i=0;i<m;i++) for(int j=0;j<6;j++){ int w=nb[path[i]][j]; if(inS[w] && abs(pos[w]-i)!=1){ printf("%s: CHORD i=%d w at %d m=%d\n",where,i,pos[w],m); return 1;} }
  return 0;
}
