function BOOL iLUaPivotC(CMatrix m_A, CVector v_b, CVector &v_x, double ep1,
                        double ep2)
   // iLUPivotC determines the solution of the linear systems Ax=b (A with
   // dimension  m times n ,  m <= n  ) using implicit LU algorithm with column pivoting
   // and explicit column interchanges, and the order of components solution
   // vector are changed
   // the type of return value of function is BOOL, true if system has a solution
   // otherwise the return value is false
// m_A  = an object of CMatrix class, denote coefficient matrix
// v_b  = an object of CVector class, denote right hand-side vector
// v_x  = an object of CVector class, denote solution vector
//        (using reference operator to output the solution vector)
// ep1  = double type value of dependency control parameter
// ep2  = double type value of residual control parameter

{
   try
   {
      CVector v_x1;
      // declare an object of CVector class
      v_x1=v_x;

      CVector v_s;
   // declare an object of CVector class, denotes the vector si=Hiai
      CMatrix m_H(1.0,m_A.m_cols);
      // declare an object of CMatrix class, denotes the Abaffian matrix,
      // the initial matrix is unit matrix
      int ki;
      // declare an integer number, denotes the ordering of pivot
      double r;
      int iflag=0;
      double d;

      int* Index;
      // declare a pointer to type integer
      Index=new int[m_A.m_cols];
      // use new operator to allocate a pointer to an array of integer with
      // dimension m_A.m_cols
      for(int ii=1;ii<=m_A.m_cols;ii++)
         Index[ii]=ii;
      // initialize the array of integer
      int i=1;

      // iteration
      while(i<=m_A.m_rows)
      {
   // compute si=Hiai
         if(i==1)
            v_s=m_A.GetRow(i).Trans();
         else
         {
            v_s[i-1]=0.0;
            for(int i1=i;i1<=m_A.m_cols;i1++)
            {
               double sum1=0.0;
               for(int j1=1;j1<i;j1++)
                  sum1=sum1+m_H.GetValue(i1,j1)*m_A.GetValue(i,j1);
                  v_s[i1]=sum1+m_A.GetValue(i,i1);
            }
         }
         // pivoting
         d=-1;
         for(int j2=i;j2<=m_A.m_cols;j2++)
         {
         if(d<fabs(v_s[j2]))
         {
            d=fabs(v_s[j2]);
            ki=j2;
         }
      }
      if(ki!=i)
   // swap i-th column and ki-th column of A
   // swap i-th component and ki-th component of xi and si
      // save ordering of pivot in Index
      {
         m_A=m_A.SwapCol(ki,i);
         v_x=v_x.SwapElement(ki,i);
         v_s=v_s.SwapElement(ki,i);
         int it;
         it=Index[i];
         Index[i]=Index[ki];
         Index[ki]=it;
      }

      r=Dot(m_A.GetRow(i),v_x1)-v_b[i];
      if(fabs(v_s[i])<=ep1)
      {
         if(fabs(r)<=ep2)
   // i-th row is linearly dependent with first i-1 rows
         {
            iflag=iflag+1;
            i=i+1;
         }
         else
           // system is incompatible
           {
              iflag=-i;
              AfxMessageBox("No Solution");
              break;
           }
       }
       else
       {
   // update solution xi
           double temp=0;
           temp=r/v_s[i];
           for(int i2=1;i2<=i;i2++)
              v_x1[i2]=v_x1[i2]-temp*m_H.GetValue(i,i2);
   // update projection matrix Hi
           if(i<m_A.m_cols)
           {
              for(int i3=i+1;i3<=m_A.m_cols;i3++)
              {
                 for(int j3=1;j3<=i;j3++)
                 {
                    double tt;
                    tt=(v_s[i3]*m_H.GetValue(i,j3))/v_s[i];
                    tt=m_H.GetValue(i3,j3)-tt;

                    m_H.SetValue(i3,j3,tt);
                 }
              }
              for(i3=1;i3<=i;i3++)
                m_H.SetValue(i,i3,0.0);
           }
           i++;
       }
       if(iflag>=0)
      // exchange components of solution to adapt the original system
      {
         for(int i4=1;i4<=m_A.m_cols;i4++)
         {
            for(int j4=1;j4<=m_A.m_cols;j4++)
            {
               if(Index[j4]==i4)
                  v_x[i4]=v_x1[j4];
            }
         }
         return(true);
      }
      else
         return(false);
   }
   catch(CErrorException *e)
   {
      AfxMessageBox(e->GetErrorInfo());
      e->Delete();
      exit(1);
   }
}
