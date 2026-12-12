#define main oldmain
#include "dlx.c"
#undef main
int main(){
  int nr=0;
  for(int s=0;s<nsh;s++){}
  // rebuild shapes manually
  int cur[7][2]; memcpy(cur,base,sizeof cur);
  for(int r=0;r<4;r++){
    int nxt[7][2];
    for(int i=0;i<7;i++){nxt[i][0]=cur[i][1];nxt[i][1]=-cur[i][0];}
    memcpy(cur,nxt,sizeof cur);
    addshape(cur);
    int mir[7][2];
    for(int i=0;i<7;i++){mir[i][0]=-cur[i][0];mir[i][1]=cur[i][1];}
    addshape(mir);
  }
  for(int s=0;s<nsh;s++){
    int w=0,h=0;
    for(int i=0;i<7;i++){if(shapes[s][i][0]+1>w)w=shapes[s][i][0]+1;if(shapes[s][i][1]+1>h)h=shapes[s][i][1]+1;}
    for(int ox=0;ox+w<=N;ox++)for(int oy=0;oy+h<=N;oy++){
      for(int i=0;i<7;i++) rowsbuf[nr][i]=(oy+shapes[s][i][1])*N+ox+shapes[s][i][0];
      nr++;
    }
  }
  initdlx(NC,nr,rowsbuf);
  printf("nn=%d R0=%d L0=%d R[1]=%d S[0]=%d S[1]=%d S[2208]=%d\n",nn,R[0],L[0],R[1],S[0],S[1],S[2208]);
  return 0;
}
