// Coordinates (x,y,z) are the axis. (u,v,w) is the displacement.
// a stands for alpha and L for lambda. s is the positive square root of 5.
ring R=(0,s),(x,y,z,u,v,w,a,L,d1,d2,d3,d4,d5,i1,i2,i3,b1,b2,b3,h),dp;
minpoly=s^2-5;
number phi=(1+s)/2;
< "blocks.inc";
< "axes.inc";
matrix U[48][16];
int i,j,k;
for(i=1;i<=16;i++){
    U[3*i-2,i]=u; U[3*i-1,i]=v; U[3*i,i]=w;
}
matrix G=Y*U;
for(i=1;i<=16;i++){for(j=1;j<=45;j++){if(deg(Cp[i,j])==0){Cp[i,j]=Cp[i,j]*h;Cm[i,j]=Cm[i,j]*h;}}}
matrix C=Cp*X;
matrix F=G*C;
< "odd.inc";
matrix E=Cp*Sp*U;
matrix T=Cm*Sm*U;
matrix O=Op*Sp*U;
matrix N=Om*Sm*U;
matrix Bp=C;
matrix Bm=Op*X;
matrix B2p=E*Bm+N*Bp;
matrix B2m=O*Bm+T*Bp;
matrix F2=G*B2p;
proc adj3(matrix M)
{
    matrix W[3][3];
    int i,j;
    for(i=1;i<=3;i++){for(j=1;j<=3;j++){
       W[i,j]=M[j%3+1,i%3+1]*M[(j+1)%3+1,(i+1)%3+1]-M[j%3+1,(i+1)%3+1]*M[(j+1)%3+1,i%3+1];
    }}
    return(W);
}
proc tr(matrix M){return(M[1,1]+M[2,2]+M[3,3]);}
proc third(map ev)
{
    matrix f=ev(F);
    matrix g=ev(G);
    matrix p=ev(B2p);
    matrix m=ev(B2m);
    matrix e=ev(E);
    matrix j=ev(N);
    matrix f2=g*p;
    matrix f3=g*(e*m+j*p);
    return(tr(adj3(f)*f3+adj3(f2)*f));
}
proc eqs(poly p)
{
    ideal J;
    if(p!=0){
        matrix co=coef(p,u*v*w);
        for(int j=1;j<=ncols(co);j++){J[j]=co[2,j];}
    }
    return(J);
}
