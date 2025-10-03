/*  yacc  file for PLUS-TIMES-POWER expressions, for copying and then
    modification (of the copy) to make a calculator for quantum
    expressions.
    It already contains C functions for use by that calculator.
    Graham Farr, Monash University
    Last updated:  14 Sept 2025
*/

        /*   declarations   */


%{
#include <stdio.h>
#include <string.h>
#include <math.h>
#include <complex.h>
#undef  I
#include <limits.h>
#include "quant.h"
int yylex(void);
void yyerror(char *);
int yydebug=0;   /*  set to 1 if using with yacc's debug/verbose flags   */
int  printMatrix(Matrix x);
Matrix  identity();
Matrix  had();
Matrix  pauliX();
Matrix  pauliY();
Matrix  pauliZ();
Matrix  cNot();
Matrix  toffoli();
Matrix  productMxMx(Matrix a, Matrix b);
Matrix  kroneckerProductMx(Matrix a, Matrix b);
Matrix  powerMx(Matrix a, int n);
Matrix  kroneckerPowerMx(Matrix a, int n);
int  printRegister(Register x);
Register  ket0();
Register  ket1();
Register  productMxReg(Matrix a, Register v);
Register  kroneckerProductReg(Register v, Register w);
Register  kroneckerPowerReg(Register v, int n);
%}

%union {
    int  iValue;
    char *str;
    Matrix  qmx;
    Register  qreg;
    double num;
};

%token  <num>  NUMBER
%token  <str>  POWER

%left '+'
%left '*'

%type  <iValue>  start
%type  <iValue>  line
%type  <iValue>  expr
%type  <iValue>  int

%start  start



%%       /*   rules section   */



start    :    line  '\n'       {  }
         |    start  line  '\n'          {  }
         ;

/*  Use  line  as the Start symbol from your Problem 2 grammar, so that
    you can enter multiple expressions in separate lines without restarting
    your parser.
*/

line     :    expr   {  printf("%d\n", $1);   }
         |        /*  allow "empty" expression  */           {     }
         ;
         

expr     :    int    {  $$ = $1;  }
         |    POWER '(' expr ',' expr ')'    {  $$ = pow($3,$5);  }
         |    expr '*' expr    {  $$ = $1 * $3;  }
         |    expr '+' expr    {  $$ = $1 + $3;  }
         ;

int      :    NUMBER             {  $$ = $1;   }
         ;


%%      /*   programs   */
        /*  Do not modify this section.  (See 3rd list item, p10.)   */


int  printMatrix(Matrix a)
/*  print the matrix  a  */
{
  int  printfReturnValue;
  int  sumPrintfReturnValue = 0;
  int  minPrintfReturnValue = INT_MAX;
  int  n = 1<<a.dim;
  double complex  aij;
  double  aijRe;
  double  aijIm;

  if  (a.dim == -1)
  {
    return  printf("Undefined matrix product used.\n");
  }

  printfReturnValue = printf("%dx%d matrix:\n", n, n);
  sumPrintfReturnValue += printfReturnValue;
  minPrintfReturnValue = (printfReturnValue < minPrintfReturnValue ?
                          printfReturnValue : minPrintfReturnValue);
  for  (int i=0; i<n; i++)
  {
    for  (int j=0; j<n; j++)
    {
      aij = a.mx[i][j];
      aijRe = creal(aij);
      aijIm = cimag(aij);
      if  (aijRe == 0)
      {
        if  (aijIm == 0)
        {
          printfReturnValue = printf("   0.0000        ");
        }
        else if  (aijIm > 0)
        {
          printfReturnValue = printf("   0.0000+%6.4lfi", aijIm);
        }
        else   /*  aijIm < 0  */
        {
          printfReturnValue = printf("   0.0000%7.4lfi", aijIm);
        }
      }
      else   /*  aijRe != 0  */
      {
        if  (aijIm == 0)
        {
          printfReturnValue = printf("  %7.4lf        ", aijRe);
        }
        else if  (aijIm > 0)
        {
          printfReturnValue = printf("  %7.4lf+%6.4lfi", aijRe, aijIm);
        }
        else   /*  aijIm < 0  */
        {
          printfReturnValue = printf("  %7.4lf%7.4lfi", aijRe, aijIm);
        }
      }
      sumPrintfReturnValue += printfReturnValue;
      minPrintfReturnValue = (printfReturnValue < minPrintfReturnValue ?
                              printfReturnValue : minPrintfReturnValue);
    }
    printfReturnValue = printf("\n");
    sumPrintfReturnValue += printfReturnValue;
    minPrintfReturnValue = (printfReturnValue < minPrintfReturnValue ?
                            printfReturnValue : minPrintfReturnValue);
  }
  if  (minPrintfReturnValue < 0)
  {
    return  minPrintfReturnValue;
  }
  else
  {
    return  sumPrintfReturnValue;
  }
}


Matrix  identity()
/*  returns the 2x2 identity matrix ((1 0) (0 1))
*/
{
  Matrix  id;
  double complex  idmx[2][2] = {
                        { 1.0,  0.0 },
                        { 0.0,  1.0 }
                      };

  id.dim = 1;
  id.mx = malloc(2*sizeof(double complex*));
  id.mx[0] = malloc(2*sizeof(double complex));
  id.mx[1] = malloc(2*sizeof(double complex));
  id.mx[0][0] = idmx[0][0];
  id.mx[0][1] = idmx[0][1];
  id.mx[1][0] = idmx[1][0];
  id.mx[1][1] = idmx[1][1];

  return  id;
}


Matrix  had()
/*  returns the 2x2 Hadamard matrix (1/sqrt(2)) * ((1 1) (1 -1))
*/
{
  Matrix  h;
  double complex  hmx[2][2] = {
                        { 1./sqrt(2),  1./sqrt(2) },
                        { 1./sqrt(2), -1./sqrt(2) }
                      };

  h.dim = 1;
  h.mx = malloc(2*sizeof(double complex*));
  h.mx[0] = malloc(2*sizeof(double complex));
  h.mx[1] = malloc(2*sizeof(double complex));
  h.mx[0][0] = hmx[0][0];
  h.mx[0][1] = hmx[0][1];
  h.mx[1][0] = hmx[1][0];
  h.mx[1][1] = hmx[1][1];

  return  h;
}


Matrix  pauliX()
/*  returns the 2x2 Pauli X matrix ((0 1) (1 0))
*/
{
  Matrix  x;
  double complex  xmx[2][2] = {
                        { 0.0,  1.0 },
                        { 1.0,  0.0 }
                      };

  x.dim = 1;
  x.mx = malloc(2*sizeof(double complex*));
  x.mx[0] = malloc(2*sizeof(double complex));
  x.mx[1] = malloc(2*sizeof(double complex));
  x.mx[0][0] = xmx[0][0];
  x.mx[0][1] = xmx[0][1];
  x.mx[1][0] = xmx[1][0];
  x.mx[1][1] = xmx[1][1];

  return  x;
}


Matrix  pauliY()
/*  returns the 2x2 Pauli Y matrix ((0 -i) (i 0))
*/
{
  Matrix  y;
  double complex  ymx[2][2] = {
                        { 0.0,        -_Complex_I },
                        { _Complex_I,  0.0 }
                      };

  y.dim = 1;
  y.mx = malloc(2*sizeof(double complex*));
  y.mx[0] = malloc(2*sizeof(double complex));
  y.mx[1] = malloc(2*sizeof(double complex));
  y.mx[0][0] = ymx[0][0];
  y.mx[0][1] = ymx[0][1];
  y.mx[1][0] = ymx[1][0];
  y.mx[1][1] = ymx[1][1];

  return  y;
}


Matrix  pauliZ()
/*  returns the 2x2 Pauli Z matrix ((1 0) (0 -1))
*/
{
  Matrix  z;
  double complex  zmx[2][2] = {
                        { 1.0,  0.0 },
                        { 0.0, -1.0 }
                      };

  z.dim = 1;
  z.mx = malloc(2*sizeof(double complex*));
  z.mx[0] = malloc(2*sizeof(double complex));
  z.mx[1] = malloc(2*sizeof(double complex));
  z.mx[0][0] = zmx[0][0];
  z.mx[0][1] = zmx[0][1];
  z.mx[1][0] = zmx[1][0];
  z.mx[1][1] = zmx[1][1];

  return  z;
}


Matrix  cNot()
/*  returns the 4x4 matrix of the CNOT gate
*/
{
  Matrix  c;
  double complex  cmx[4][4] =
      { {1.0, 0.0, 0.0, 0.0},
        {0.0, 1.0, 0.0, 0.0},
        {0.0, 0.0, 0.0, 1.0},
        {0.0, 0.0, 1.0, 0.0},
      };

  c.dim = 2;
  c.mx = malloc(4*sizeof(double complex*));
  for  (int i=0; i<4; i++)
  {
    c.mx[i] = malloc(4*sizeof(double complex));
    for  (int j=0; j<4; j++)
    {
      c.mx[i][j] = cmx[i][j];
    }
  }

  return  c;
}



Matrix  toffoli()
/*  returns the 8x8 matrix of the Toffoli gate
*/
{
  Matrix  t;
  double complex  tmx[8][8] =
      { {1.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0},
        {0.0, 1.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0},
        {0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 0.0, 0.0},
        {0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 0.0},
        {0.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0},
        {0.0, 0.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0},
        {0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 1.0},
        {0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 1.0, 0.0}
      };

  t.dim = 3;
  t.mx = malloc(8*sizeof(double complex*));
  for  (int i=0; i<8; i++)
  {
    t.mx[i] = malloc(8*sizeof(double complex));
    for  (int j=0; j<8; j++)
    {
      t.mx[i][j] = tmx[i][j];
    }
  }

  return  t;
}


Matrix  productMxMx(Matrix a, Matrix b)
/*  multiply two square matrices representing quantum circuits  */
{
  Matrix c;
  int  n = 1<<a.dim;
  double complex  sum;

  if  (a.dim == b.dim && a.dim >= 0)
  {
    c.dim = a.dim;
    c.mx = malloc(n*sizeof(double complex*));
    for  (int i=0; i<n; i++)
    {
      c.mx[i] = malloc(n*sizeof(double complex));
      for  (int j=0; j<n; j++)
      {
        sum = 0.0;
        for  (int k=0; k<n; k++)
        {
          sum += a.mx[i][k] * b.mx[k][j];
        }
        c.mx[i][j] = sum;
      }
    }
  }
  else   /*  matrix product undefined   */
  {
    c.dim = -1;
    c.mx = malloc(sizeof(double complex*));
  }

  return  c;
}


Matrix  powerMx(Matrix a, int n)
/*  compute the n-th power, using ordinary matrix multiplication,
    of a square matrix representing a quantum circuit
*/
{
  Matrix c;
  int  d;
  int  i, j;

  d = a.dim;
  if  (d >= 0 && n >= 0)   /*  power defined  */
  {
    if  (n==0)
    {
      /*  c  =  the dxd identity matrix
      */
      c.dim = d;
      c.mx = malloc(d*sizeof(double complex*));
      for  (i=0; i<d; i++)
      {
        c.mx[i] = malloc(d*sizeof(double complex));
        for  (j = 0; j < i; j++)
        {
          c.mx[i][j] = 0.0;
        }
        c.mx[i][i] = 1.0;
        for  (j = i+1; j < d; j++)
        {
          c.mx[i][j] = 0.0;
        }
      }
      return  c;
    }
    else if  (n==1)
    {
      return  a;
    }
    else   /*  n>=2  */
    {
      /*  Initially,  c = square of  a.  */
      c = productMxMx(a,a); 
      /*  If  n == 2, we are done; otherwise, find n-th
          power of  a  by repeatedly doing
              new c  :=  c * a.
      */
      for  (i=3; i<= n; i++)
      {
        c = productMxMx(c,a); 
      }
    }
  }
  else   /*  a  undefined or  n < 0   */
  {
    /*  c := error matrix  */
    c.dim = -1;
    c.mx = malloc(sizeof(double complex*));
  }

  return  c;
}


Matrix  kroneckerProductMx(Matrix a, Matrix b)
/*  compute the Kronecker product of two square matrices representing
    quantum circuits
*/
{
  Matrix c;
  int  na;
  int  nb;
  int  n;

  if  (a.dim >= 0 && b.dim >= 0)
  {
    na = 1<<a.dim;
    nb = 1<<b.dim;
    c.dim = a.dim+b.dim;
    n = 1<<c.dim;
    c.mx = malloc(n*sizeof(double complex*));
    for  (int ia=0; ia<na; ia++)
    {
      for  (int ib=0; ib<nb; ib++)
      {
        c.mx[ia*nb+ib] = malloc(n*sizeof(double complex));
        for  (int ja=0; ja<na; ja++)
        {
          for  (int jb=0; jb<nb; jb++)
          {
            c.mx[ia*nb+ib][ja*nb+jb] = a.mx[ia][ja] * b.mx[ib][jb];
          }
        }
      }
    }
  }
  else   /*  at least one of  a, b  is undefined   */
  {
    /*  c := error matrix  */
    c.dim = -1;
    c.mx = malloc(sizeof(double complex*));
  }

  return  c;
}


Matrix  kroneckerPowerMx(Matrix a, int n)
/*  compute the n-th Kronecker power of a square matrix representing
    a quantum circuit, where  n  is a nonnegative integer
*/
{
  Matrix c;
  int  i;

  if  (a.dim >= 0 && n >= 0)   /*  Kronecker power defined  */
  {
    if  (n==0)
    {
      /*  c  =  the 1x1 matrix (dimension 0) with sole entry 1,
                i.e., (1), which is the identity with respect to
                Kronecker product
      */
      c.dim = 0;
      c.mx = malloc(sizeof(double complex*));
      c.mx[0] = malloc(sizeof(double complex));
      c.mx[0][0] = 1.0;
      return  c;
    }
    else if  (n==1)
    {
      return  a;
    }
    else   /*  n>=2  */
    {
      /*  Initially,  c = Kronecker square of  a.  */
      c = kroneckerProductMx(a,a); 
      /*  If  n == 2, we are done; otherwise, find n-th Kronecker
          power of  a  by repeatedly doing
              new c  :=  c (x) a.
      */
      for  (i=3; i<= n; i++)
      {
        c = kroneckerProductMx(c,a); 
      }
    }
  }
  else   /*  a  undefined or  n < 0   */
  {
    /*  c := error matrix  */
    c.dim = -1;
    c.mx = malloc(sizeof(double complex*));
  }

  return  c;
}



int  printRegister(Register v)
/*  print the register  v  */
{
  int  printfReturnValue;
  int  sumPrintfReturnValue = 0;
  int  minPrintfReturnValue = INT_MAX;
  int  n = 1<<v.dim;
  double complex  vi;
  double  viRe;
  double  viIm;

  if  (v.dim == -1)
  {
    return  printf("Undefined product used.\n");
  }

  printfReturnValue = printf("%d-qubit register, %d-element vector:\n", v.dim, n);
  sumPrintfReturnValue += printfReturnValue;
  minPrintfReturnValue = (printfReturnValue < minPrintfReturnValue ?
                          printfReturnValue : minPrintfReturnValue);
  for  (int i=0; i<n; i++)
  {
      vi = v.reg[i];
      viRe = creal(vi);
      viIm = cimag(vi);
      if  (viRe == 0)
      {
        if  (viIm == 0)
        {
          printfReturnValue = printf("   0.0000        \n");
        }
        else if  (viIm > 0)
        {
          printfReturnValue = printf("   0.0000+%6.4lfi\n", viIm);
        }
        else   /*  viIm < 0  */
        {
          printfReturnValue = printf("   0.0000%7.4lfi\n", viIm);
        }
      }
      else   /*  viRe != 0  */
      {
        if  (viIm == 0)
        {
          printfReturnValue = printf("  %7.4lf        \n", viRe);
        }
        else if  (viIm > 0)
        {
          printfReturnValue = printf("  %7.4lf+%6.4lfi\n", viRe, viIm);
        }
        else   /*  viIm < 0  */
        {
          printfReturnValue = printf("  %7.4lf%7.4lfi\n", viRe, viIm);
        }
      }
      sumPrintfReturnValue += printfReturnValue;
      minPrintfReturnValue = (printfReturnValue < minPrintfReturnValue ?
                              printfReturnValue : minPrintfReturnValue);
  }
  if  (minPrintfReturnValue < 0)
  {
    return  minPrintfReturnValue;
  }
  else
  {
    return  sumPrintfReturnValue;
  }
}


Register  ket0()
/*  returns the column vector with entries  ( 1 0 ),  representing
    the elementary register with one qubit often denoted by  |0>,
    treated as an array of two elements indexed by 0 & 1.
*/
{
  Register  v;

  v.dim = 1;
  v.reg = malloc(2*sizeof(double complex));
  v.reg[0] = 1.0;
  v.reg[1] = 0.0;

  return  v;
}


Register  ket1()
/*  returns the column vector with entries  ( 0 1 ),  representing
    the elementary register with one qubit often denoted by  |1>,
    treated as an array of two elements indexed by 0 & 1.
*/
{
  Register  v;

  v.dim = 1;
  v.reg = malloc(2*sizeof(double complex));
  v.reg[0] = 0.0;
  v.reg[1] = 1.0;

  return  v;
}


/*
Register  elemReg(int dim, int posnOf1)
    returns a register with  dim  qubits, treated as an array
    of  n := 2^dim  elements indexed by  0..(n-1), with all
    elements 0.0 except for the one indexed by  2^posnOf1,
    where  0 <= posnOf1 < dim.

{
  int  n = 1<<v.dim;
  Register  v;

  v.dim = 2;
  v.reg = malloc(n*sizeof(double complex));
  for  (int i=0; i<n; i++)
  {
    v.reg[i] = 0.0;
  }
  v.reg[1<<posnOf1] = 1.0;

  return  v;
}
*/


Register  productMxReg(Matrix a, Register v)
/*  multiply the matrix  a, representing a quantum circuit, by the
    vector  v, representing a quantum register.
*/
{
  Register  u;
  int  n = 1<<a.dim;
  double complex  sum;

  if  (a.dim == v.dim && a.dim >= 0)
  {
    u.dim = a.dim;
    u.reg = malloc(n*sizeof(double complex));
    for  (int i=0; i<n; i++)
    {
        sum = 0.0;
        for  (int k=0; k<n; k++)
        {
          sum += a.mx[i][k] * v.reg[k];
        }
        u.reg[i] = sum;
    }
  }
  else   /*  matrix product undefined   */
  {
    u.dim = -1;
    /*u.reg = malloc(sizeof(double complex*));*/
  }

  return  u;
}


Register  kroneckerProductReg(Register v, Register w)
/*  compute the Kronecker product of two vectors representing
    quantum registers
*/
{
  Register  u;
  int  nv;
  int  nw;
  int  n;

  if  (v.dim >= 0 && w.dim >= 0)
  {
    nv = 1<<v.dim;
    nw = 1<<w.dim;
    u.dim = v.dim+w.dim;
    n = 1<<u.dim;
    u.reg = malloc(n*sizeof(double complex));
    for  (int iv=0; iv<nv; iv++)
    {
      for  (int iw=0; iw<nw; iw++)
      {
        u.reg[iv*nw+iw] = v.reg[iv] * w.reg[iw];
      }
    }
  }
  else   /*  at least one of  v, w  is undefined   */
  {
    u.dim = -1;
  }

  return  u;
}


Register  kroneckerPowerReg(Register v, int n)
/*  compute the n-th Kronecker power of a vector representing
    a quantum register
*/
{
  Register w;
  int  i;

  if  (v.dim >= 0 && n >= 0)   /*  Kronecker power defined  */
  {
    if  (n==0)
    {
      /*  w  =  the 1x1 vector (dimension 0) with sole entry 1,
                i.e., (1), which is the identity with respect to
                Kronecker product
      */
      w.dim = 0;
      w.reg = malloc(sizeof(double complex));
      w.reg[0] = 1.0;
      return  w;
    }
    else if  (n==1)
    {
      return  v;
    }
    else   /*  n>=2  */
    {
      /*  Initially,  w = Kronecker square of  v.  */
      w = kroneckerProductReg(v,v); 
      /*  If  n == 2, we are done; otherwise, find n-th Kronecker
          power of  v  by repeatedly doing
              new w  :=  w (x) v.
      */
      for  (i=3; i<= n; i++)
      {
        w = kroneckerProductReg(w,v); 
      }
    }
  }
  else   /*  v  undefined or  n < 0   */
  {
    /*  w := error  */
    w.dim = -1;
  }

  return  w;
}


/*
void yyerror(char *s) {
      fprintf(stderr, "%s\n", s);
      fprintf(stderr, "line %d: %s\n", yylineno, s);
}
*/





int main(void) {
    yyparse();
    return 0;
}
