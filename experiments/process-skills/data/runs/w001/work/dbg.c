#include <stdio.h>
#include <time.h>
int main(){clock_t t=clock(); printf("%f\n",(double)(clock()-t)/CLOCKS_PER_SEC); return 0;}
