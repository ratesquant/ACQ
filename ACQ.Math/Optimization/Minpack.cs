using System;
using System.Collections.Generic;
using System.Text;
using static System.Math;


/* MINPACK
 * Solves or minimizes the sum of squares of m nonlinear
 * functions of n variables.
 *
 * From public domain Fortran version
 * of Argonne National Laboratories MINPACK
 *     argonne national laboratory. minpack project. march 1980.
 *     burton s. garbow, kenneth e. hillstrom, jorge j. more
 * C translation by Steve Moshier
 * Joachim Wuttke converted the source into C++ compatible ANSI style
 * and provided a simplified interface
*/
/*
 Example Output:
current iteration, objective function (sqrt(sum of squares)), currect action
 
it, 0, norm, 4.91934955049954, starting minimization
it, 1, norm, 4.91934692088387, determining gradient
it, 1, norm, 4.91934865607237, determining gradient
it, 1, norm, 48.3999971882048, trying step in gradient direction
it, 1, norm, 2.09717593612417, trying step in gradient direction
it, 2, norm, 2.09717516885298, determining gradient
it, 2, norm, 2.09717563113184, determining gradient
it, 2, norm, 3.1776763306515, trying step in gradient direction
it, 2, norm, 1.7810964624528, trying step in gradient direction
it, 3, norm, 1.78109630289632, determining gradient
it, 3, norm, 1.78109642225597, determining gradient
it, 3, norm, 1.61998179061837, trying step in gradient direction

starting minimization - calculating value of objective function for initial guess F(x0)
determining gradient  - calculating gradient of objective function, reported value is F(x0+dxi)                        
trying step in gradient direction - step in gradient direction (actually in LM direction) if value of 
                                     objective function is increased then step size is reduced
NOTE: 
 1. number of gradient evaluation is equal to number of parameters 
 2. number of steps in gradient direction per iteration is an indication of algorithm performance
    if large number of steps per iteration is required then algorithm have difficulties approximating objective function. 
    one step per iteration usually indicates good convergence.
 3. Best indication of minimum is when fvec (components of obj. function) is orthogonal to the columns of the jacobian 
 */
namespace ACQ.Math.Optimization
{  

    /// <summary>
    /// Handles simple positivity (x>0) and box constrains (b>x>a)    
    /// </summary>
    public class MinPackConstrainedSolver
    {
        private MinPack m_minpack;

        protected internal MinPackData.user_func_delegate user_func = null;
        private double[] m_low;
        private double[] m_up;
        private int[] m_nbd;

        public MinPack Solver
        {
            get
            {
                return m_minpack;
            }
        }
        public MinPackConstrainedSolver(MinPackData.user_func_delegate func)
        {
            user_func = func;
            m_minpack = new MinPack();
        }

        /// <summary>
        /// Solves with box constrains
        /// </summary>
        /// <param name="n"></param>
        /// <param name="vParams"></param>
        /// <param name="low"></param>
        /// <param name="hi"></param>
        /// <param name="control"></param>
        public void Solve(int n, double[] vParams, double[] low, double[] hi, MinPackControl control)
        {
            if (vParams.Length != low.Length || low.Length != hi.Length)
                throw new Exception("Number of contrains should be the same as number of parameters");

            double[] x = new double[n];
            double[] y = new double[n];

            for (int i = 0; i < n; i++)
            {
                x[i] = i;
                y[i] = 0;
            }

            m_low = low;
            m_up = hi;
            
            MinPackData data = new MinPackData(x, y, box_user_func);
            
            m_minpack.Solve(vParams, data, control);
            
            for (int i = 0; i < x.Length; i++)
            {
                vParams[i] = m_low[i] + 0.5 * (OptimizationMath.Sin(vParams[i]) + 1) * (m_up[i] - m_low[i]);
            }
        }
        private double[] box_user_func(double[] x)
        {
            double[] box_x = new double[x.Length];

            for (int i = 0; i < x.Length; i++)
            {
                box_x[i] = m_low[i] + 0.5 * (OptimizationMath.Sin(x[i]) + 1) * (m_up[i] - m_low[i]);
            }
            return user_func(box_x);
        }

        /// <summary>
        /// Solves with positivity constrains
        /// </summary>
        /// <param name="n"></param>
        /// <param name="vParams"></param>
        /// <param name="control"></param>
        public void Solve(int n, double[] vParams, MinPackControl control)
        {            
            double[] x = new double[n];
            double[] y = new double[n];

            for (int i = 0; i < n; i++)
            {
                x[i] = i;
                y[i] = 0;
            }
            
            MinPackData data = new MinPackData(x, y, pos_user_func);
            
            m_minpack.Solve(vParams, data, control);

            for (int i = 0; i < vParams.Length; i++)
            {
                vParams[i] = vParams[i] * vParams[i];
            } 
        }

        /// <summary>
        /// Solves unconstrained least square problem
        /// </summary>
        /// <param name="n"></param>
        /// <param name="vParams"></param>
        /// <param name="control"></param>
        public void SolveUnconstrained(int n, double[] vParams, MinPackControl control)
        {
            double[] x = new double[n];
            double[] y = new double[n];

            for (int i = 0; i < n; i++)
            {
                x[i] = i;
                y[i] = 0;
            }

            MinPackData data = new MinPackData(x, y, user_func);

            m_minpack.Solve(vParams, data, control);
        }
        
        private double[] pos_user_func(double[] x)
        {
            double[] pos_x = new double[x.Length];

            for (int i = 0; i < x.Length; i++)
            {
                pos_x[i] = x[i] * x[i];
            }
            return user_func(pos_x);
        }


        /// <summary>
        /// Solved box constrained least squares problem
        /// </summary>
        /// <param name="n">number of residuals</param>
        /// <param name="vParams">number of variables</param>
        /// <param name="low">lower boundary</param>
        /// <param name="up">upper boundary</param>
        /// <param name="nbd">type of constrain: 0 - no constraints, 1 - only lower boundary, 2 - both lower and upper boundaries, 3-only upper boundary </param>
        /// <param name="control"></param>
        public double[] Solve(int n, double[] vParams, double[] low, double[] up, int[] nbd, MinPackControl control)
        {
            if (vParams.Length != low.Length || low.Length != up.Length || low.Length != nbd.Length)
                throw new Exception("Number of contrains should be the same as number of parameters");

            double[] x = new double[n];
            double[] y = new double[n];

            for (int i = 0; i < n; i++)
            {
                x[i] = i;
                y[i] = 0;
            }

            m_low = low;
            m_up = up;
            m_nbd = nbd;
            
            MinPackData data = new MinPackData(x, y, bound_user_func);
                        
            m_minpack.Solve(vParams, data, control);

            return apply_constraints(vParams);
        }

        /// <summary>
        /// type of constrain: 0 - no constraints, 1 - only lower boundary, 2 - both lower and upper boundaries, 3-only upper boundary 
        /// </summary>
        /// <param name="x"></param>
        /// <returns></returns>
        private double[] apply_constraints(double[] x)
        {
            double[] box_x = new double[x.Length];

            for (int i = 0; i < x.Length; i++)
            {
                switch (m_nbd[i])
                {
                    case 0: box_x[i] = x[i];
                        break;
                    case 1: box_x[i] = x[i] * x[i] + m_low[i];
                        break;
                    case 2: box_x[i] = m_low[i] + 0.5 * (OptimizationMath.Sin(x[i]) + 1) * (m_up[i] - m_low[i]);
                        break;
                    case 3: box_x[i] = m_up[i] - x[i] * x[i];
                        break;
                }
            }
            return box_x;  
        }

        private double[] bound_user_func(double[] x)
        {
            return user_func(apply_constraints(x));
        }
    }
    /// <summary>
    /// Set of static functions that provide simple interface to minpack
    /// </summary>
    public class MinPackSolver
    {    
        /// <summary>
        /// Solves least squares problem: finds min of  sum_i[ (f(params))^2  ]
        /// </summary>
        /// <param name="n">number of functions (residuals)</param>
        /// <param name="vFactors">Parameters</param>
        /// <param name="func">function that returns residuals</param>
        /// <returns></returns>
        public static MinPackControl SolveLeastSquares(int n, double[] vParams, MinPackData.user_func_delegate func)
        {
            double[] x = new double[n];
            double[] y = new double[n];

            for (int i = 0; i < n; i++)
            {
                x[i] = i;
                y[i] = 0;
            }

            MinPackControl control = new MinPackControl();
            MinPack minpack = new MinPack();
            MinPackData data = new MinPackData(x, y, func);

            minpack.Silent = true;            
            minpack.Solve(vParams, data, control);

            return control;
        }
        public static void SolveLeastSquares(int n, double[] vParams, MinPackControl control, MinPackData.user_func_delegate func, bool bSilent)
        {
            double[] x = new double[n];
            double[] y = new double[n];

            for (int i = 0; i < n; i++)
            {
                x[i] = i;
                y[i] = 0;
            }

            MinPack minpack = new MinPack();
            MinPackData data = new MinPackData(x, y, func);

            minpack.Silent = bSilent;            
            minpack.Solve(vParams, data, control);
        }
     }
    public class MinPackControl
    {
        public double ftol;       // relative error desired in the sum of squares.
        public double xtol;       // relative error between last two approximations.
        public double gtol;       // orthogonality desired between fvec and its derivs.
        public double epsilon;    // relative error of the objective function.(used to calculate the jacobian by finite differences)
        public double stepbound;  // initial bound to steps in the outer loop.
        public double fnorm;      // norm of the residue vector fvec.
        public int maxcall;       // maximum number of iterations.
        public int nfev;          // actual number of iterations.
        public int info;          // status of minimization.        

        private string[] lm_shortmsg;
        private string[] lm_infmsg;

        public bool IsSuccessful
        {
            get { return (info == 1 || info == 2 || info == 3 || info == 4); }
        }

        public string Status
        {
            get 
            {
                if (info < 0)
                    return lm_infmsg[10];
                else if (info<10)
                    return lm_infmsg[info];
                else
                    return "MINPACK: unknow status";
            }
        }

        public MinPackControl()
        {   
            //stepbound is a positive input variable used in determining the
         	//initial step bound. this bound is set to the product of
         	//factor and the euclidean norm of diag*x if nonzero, or else
         	//to factor itself. in most cases factor should lie in the
         	//interval (.1,100.). 100. is a generally recommended value.
            
            maxcall = 100;
            epsilon = 1.0e-14; //epsilon is relative error of the objective function.  Note that epsilon can not be
         	                   //smaller than the machine precision that is equal to 2.220446049250313e-016 on 32bit system 
            stepbound = 100; //(.1,100.). 100. 
            ftol = 1.0e-14;
            xtol = 1.0e-14;
            gtol = 1.0e-14;

          lm_shortmsg = new string[] {
            "Minpack: BAD - invalid input",
            "Minpack: GOOD - success (f)", 
            "Minpack: GOOD - success (p)",
            "Minpack: GOOD - success (f,p)",
            "Minpack: GOOD - success (grad)",
            "Minpack: BAD - call limit",
            "Minpack: OK - failed (f)",
            "Minpack: OK - failed (p)",
            "Minpack: OK - failed (o)",
            "Minpack: BAD - no memory",
            "Minpack: (?!) - user break" };

            lm_infmsg = new string[] {
                "Minpack: BAD - improper input parameters",
                "Minpack: GOOD - both actual and predicted relative reductions in the sum of squares are at most ftol",
                "Minpack: GOOD - relative error between two consecutive iterates is at most xtol",
                "Minpack: GOOD - conditions for xtol and ytol both hold",
                "Minpack: GOOD - fvec is orthogonal to the columns of the jacobian to at most gtol",
                "Minpack: BAD - number of calls to objective function has reached specified limit",
                "Minpack: OK - ftol is too small. no further reduction in the sum of squares is possible",
                "Minpack: OK - xtol is too small. no further improvement in approximate solution x possible",
                "Minpack: OK - gtol is too small. fvec is orthogonal to the columns of the jacobian to machine precision",
                "Minpack: BAD - not enough memory",
                "Minpack: (?!) - break requested within function evaluation"};
        }
        public void PrintResults()
        {
            PrintResults(false);
        }

        public void PrintResults(bool bVersbose)
        {
            if (info < 0) return;
            Console.WriteLine("{0} after {1} evaluations", bVersbose ? lm_infmsg[info] : lm_shortmsg[info], nfev);
            Console.WriteLine("Norm {0} ", fnorm);            
        }
    }

    /// <summary>
    /// TODO: how to make MinPackData private for everybody except for MinPack 
    /// </summary>
    public class MinPackData
    {
        public delegate double[] user_func_delegate(double[] p);
        protected internal double[] user_t;
        protected internal double[] user_y;

        protected internal user_func_delegate user_func = null;
        
        /// <summary>
        /// Creates data for minimizing sum_i[(func(parameters)[i] - y[i])^2].
        /// The function must return model values, not residuals.
        /// </summary>
        /// <param name="t">Independent data values associated with the observations.</param>
        /// <param name="y">Observed values to fit.</param>
        /// <param name="func">Returns the model values for the supplied parameters.</param>
        public MinPackData(double[] t, double[] y, user_func_delegate func)
        {
            user_t = t;
            user_y = y;
            user_func = func;
        }

        public MinPackData(double[] y, user_func_delegate func)
        {
            user_t = new double[y.Length];
            user_y = y;
            user_func = func;

            for (int i = 0; i < user_t.Length; i++)
            {
                user_t[i] = i;
            }
        }
    }

    public class MinPack : OptimizationBase
    {
        public enum enIterationInfo
        {
            /// <summary>
            /// starting minimization
            /// </summary>
            Start,
            /// <summary>
            /// trying step in gradient direction
            /// </summary>
            Step,
            /// <summary>
            /// determining gradient
            /// </summary>
            Gradient,            
            End
        }

        public delegate void IterationEvent(object sender, enIterationInfo info, int it, double[] x);
        public event IterationEvent IterationAction;

        protected void OnIteration(object sender, enIterationInfo info, int it, double[] x)
        {
            if (IterationAction != null)
                IterationAction(sender,info, it, x);
        }

        private bool m_bVerbose = false;
        private bool m_bSilent  = false; //if silent true it will override Verbose

        public bool Verbose { get { return m_bVerbose; } set { m_bVerbose = value; } }
        public bool Silent { get { return m_bSilent; } set { m_bSilent = value; } }

        private double LM_MACHEP    = 2.2204460492503131e-16;
        private double LM_DWARF     = 2.2250738585072014e-308;
        
        public delegate void lm_print_ftype(int n_par, double[] par, int m_dat, double[] fvec, MinPackData data,
            int iflag, int iter, int nfev );
        
        public delegate void lm_evaluate_ftype(double[] par, int m_dat, double[] fvec, MinPackData data, ref int info );


        private void lm_print_default(int n_par, double[] par, int m_dat, double[] fvec,
                       MinPackData data, int iflag, int iter, int nfev)
        {
            switch (iflag)
            {
                case 2:
                    OnIteration(this, enIterationInfo.Step, iter, par);
                    break;
                case 1:
                    OnIteration(this, enIterationInfo.Gradient, iter, par);
                    break;
                case 0:
                    OnIteration(this, enIterationInfo.Start, iter, par);
                    break;
                case -1:
                    OnIteration(this, enIterationInfo.End, iter, par);
                    break;
            }

            if (m_bSilent) return;

            double  y, t, norm;
            int i;

            norm = lm_enorm(fvec, m_dat);

            switch (iflag)
            {
                case 2:
                    Console.WriteLine("it {0,3} norm {1,14:E6} trying step in gradient direction", iter, norm);                    
                    break;
                case 1:
                    Console.WriteLine("it {0,3} norm {1,14:E6} determining gradient", iter, norm);                    
                    break;
                case 0:
                    Console.WriteLine("it {0,3} norm {1,14:E6} starting minimization", iter, norm);                    
                    break;
                case -1:
                    Console.WriteLine("it {0,3} norm {1,14:E6} terminated after {2,3} evaluations", iter, norm, nfev);                    
                    break;
            }

            if (m_bVerbose)
            {
                Console.Write("params: ");
                for (i = 0; i < n_par; ++i)
                    Console.Write("{0,14:E6} ", par[i]);
                Console.WriteLine("");
            }            

            //if terminated
            if (iflag == -1)
            {
                Console.WriteLine(" Fitting data as follows:");

                for (i = 0; i < m_dat; ++i)
                {
                    t = (data.user_t)[i];
                    y = (data.user_y)[i];
                    double fit = y - fvec[i];
                    Console.WriteLine(" t[{0,2}]={1,14:E6} y={2,14:E6} fit={3,14:E6} residue={4,10:E2}",
                            i, t, y, fit, fvec[i]);
                }
            }
        }

        /* 
         *	par is an input array. At the end of the minimization, it contains
         *        the approximate solution vector.
         *
         *	m_dat is a positive integer input variable set to the number
         *	  of functions.
         *
         *	fvec is an output array of length m_dat which contains the function
         *        values the square sum of which ought to be minimized.
         *
         *	data is a read-only pointer to lm_data_type, as specified by lmuse.h.
         *
         *      info is an integer output variable. If set to a negative value, the
         *        minimization procedure will stop.
         */
        private void lm_evaluate_default(double[] par, int m_dat, double[] fvec,
                          MinPackData data, ref int info)        
        {
            int i;
            double[] temp = data.user_func(par);            
            for (i = 0; i < m_dat; i++)
                fvec[i] = data.user_y[i] - temp[i];
            
            //info = 0; // to prevent a 'unused variable' warning
            // if <parameters drifted away> { *info = -1; } 
        }


        public void Solve(double[] par, MinPackData data, MinPackControl control)
        {
            if (par == null)
                throw new ArgumentNullException("par");
            if (data == null)
                throw new ArgumentNullException("data");
            if (control == null)
                throw new ArgumentNullException("control");
            if (data.user_t == null || data.user_y == null || data.user_func == null)
                throw new ArgumentException("Minpack data is incomplete.", "data");
            if (data.user_t.Length != data.user_y.Length)
                throw new ArgumentException("Independent and dependent data lengths must match.", "data");
            if (control.maxcall < 1)
                throw new ArgumentOutOfRangeException("control", "Maximum call count must be at least 1.");

            lm_minimize(data.user_y.Length, par.Length, par, lm_evaluate_default, lm_print_default, data, control);
        }

        private void lm_minimize(int m_dat, int n_par, double[] par, lm_evaluate_ftype evaluate, lm_print_ftype printout, MinPackData data, MinPackControl control)
        {
            double[] fvec, diag, fjac, qtf, wa1, wa2, wa3, wa4;
            int[] ipvt;

            int n = n_par;
            int m = m_dat;

            try
            {
                fvec = new double[m];
                diag = new double[n];
                qtf = new double[n];
                fjac = new double[n * m];
                wa1 = new double[n];
                wa2 = new double[n];
                wa3 = new double[n];
                wa4 = new double[m];
                ipvt = new int[n];
            }
            catch
            {
                control.info = 9;
                return;
            }

            //perform fit.
            control.info = 0;
            control.nfev = 0;

            // this goes through the modified legacy interface:
            lm_lmdif( m, n, par, fvec, control.ftol, control.xtol, control.gtol,
                      control.maxcall*(n+1), control.epsilon, diag, 1,
                      control.stepbound, ref control.info,
                      ref control.nfev, fjac, ipvt, qtf, wa1, wa2, wa3, wa4,
                      evaluate, printout, data );

            control.fnorm = lm_enorm(fvec, m);
            printout(n, par, m, fvec, data, -1, 0, control.nfev);

            MaximumIterations = control.maxcall * (n + 1);
            IterationCount = control.nfev / OptimizationMath.Max(1, n + 1);
            EvaluationCount = control.nfev;
            if (control.info < 0 ) control.info = 10;
        }

        // ***** the low-level legacy interface for full control.

        private void lm_lmdif( int m, int n, double[] x, double[] fvec, double ftol, double xtol,
                       double gtol, int maxfev, double epsfcn, double[] diag, int mode,
                       double factor, ref int info, ref int nfev, 
                       double[] fjac, int[] ipvt, double[] qtf,
                       double[] wa1, double[] wa2, double[] wa3, double[] wa4,
                       lm_evaluate_ftype evaluate, lm_print_ftype printout,
                       MinPackData data )
        {
        /*
         *   the purpose of lmdif is to minimize the sum of the squares of
         *   m nonlinear functions in n variables by a modification of
         *   the levenberg-marquardt algorithm. the user must provide a
         *   subroutine evaluate which calculates the functions. the jacobian
         *   is then calculated by a forward-difference approximation.
         *
         *   the multi-parameter interface lm_lmdif is for users who want
         *   full control and flexibility. most users will be better off using
         *   the simpler interface lmfit provided above.
         *
         *   the parameters are the same as in the legacy FORTRAN implementation,
         *   with the following exceptions:
         *      the old parameter ldfjac which gave leading dimension of fjac has
         *        been deleted because this C translation makes no use of two-
         *        dimensional arrays;
         *      the old parameter nprint has been deleted; printout is now controlled
         *        by the user-supplied routine *printout;
         *      the parameter field *data and the function parameters *evaluate and
         *        *printout have been added; they help avoiding global variables.
         *
         *   parameters:
         *
         *	m is a positive integer input variable set to the number
         *	  of functions.
         *
         *	n is a positive integer input variable set to the number
         *	  of variables. n must not exceed m.
         *
         *	x is an array of length n. on input x must contain
         *	  an initial estimate of the solution vector. on output x
         *	  contains the final estimate of the solution vector.
         *
         *	fvec is an output array of length m which contains
         *	  the functions evaluated at the output x.
         *
         *	ftol is a nonnegative input variable. termination
         *	  occurs when both the actual and predicted relative
         *	  reductions in the sum of squares are at most ftol.
         *	  therefore, ftol measures the relative error desired
         *	  in the sum of squares.
         *
         *	xtol is a nonnegative input variable. termination
         *	  occurs when the relative error between two consecutive
         *	  iterates is at most xtol. therefore, xtol measures the
         *	  relative error desired in the approximate solution.
         *
         *	gtol is a nonnegative input variable. termination
         *	  occurs when the cosine of the angle between fvec and
         *	  any column of the jacobian is at most gtol in absolute
         *	  value. therefore, gtol measures the orthogonality
         *	  desired between the function vector and the columns
         *	  of the jacobian.
         *
         *	maxfev is a positive integer input variable. termination
         *	  occurs when the number of calls to lm_fcn is at least
         *	  maxfev by the end of an iteration.
         *
         *	epsfcn is an input variable used in determining a suitable
         *	  step length for the forward-difference approximation. this
         *	  approximation assumes that the relative errors in the
         *	  functions are of the order of epsfcn. if epsfcn is less
         *	  than the machine precision, it is assumed that the relative
         *	  errors in the functions are of the order of the machine
         *	  precision.
         *
         *	diag is an array of length n. if mode = 1 (see below), diag is
         *        internally set. if mode = 2, diag must contain positive entries
         *        that serve as multiplicative scale factors for the variables.
         *
         *	mode is an integer input variable. if mode = 1, the
         *	  variables will be scaled internally. if mode = 2,
         *	  the scaling is specified by the input diag. other
         *	  values of mode are equivalent to mode = 1.
         *
         *	factor is a positive input variable used in determining the
         *	  initial step bound. this bound is set to the product of
         *	  factor and the euclidean norm of diag*x if nonzero, or else
         *	  to factor itself. in most cases factor should lie in the
         *	  interval (.1,100.). 100. is a generally recommended value.
         *
         *	info is an integer output variable that indicates the termination
         *        status of lm_lmdif as follows:
         *
         *   info < 0  termination requested by user-supplied routine *evaluate;
         *	 info = 0  improper input parameters;
         *	 info = 1  both actual and predicted relative reductions in the sum of squares are at most ftol;
         *   info = 2  relative error between two consecutive iterates is at most xtol;
         *   info = 3  conditions for info = 1 and info = 2 both hold;
         *
         *	  info = 4  the cosine of the angle between fvec and any
         *		    column of the jacobian is at most gtol in
         *		    absolute value;
         *	  info = 5  number of calls to lm_fcn has reached or
         *		    exceeded maxfev;
         *	  info = 6  ftol is too small. no further reduction in
         *		    the sum of squares is possible;
         *	  info = 7  xtol is too small. no further improvement in
         *		    the approximate solution x is possible;
         *	  info = 8  gtol is too small. fvec is orthogonal to the
         *		    columns of the jacobian to machine precision;
         *
         *	nfev is an output variable set to the number of calls to the
         *        user-supplied routine *evaluate.
         *
         *	fjac is an output m by n array. the upper n by n submatrix
         *	  of fjac contains an upper triangular matrix r with
         *	  diagonal elements of nonincreasing magnitude such that
         *
         *		 t     t	   t
         *		p *(jac *jac)*p = r *r,
         *
         *	  where p is a permutation matrix and jac is the final
         *	  calculated jacobian. column j of p is column ipvt(j)
         *	  (see below) of the identity matrix. the lower trapezoidal
         *	  part of fjac contains information generated during
         *	  the computation of r.
         *
         *	ipvt is an integer output array of length n. ipvt
         *	  defines a permutation matrix p such that jac*p = q*r,
         *	  where jac is the final calculated jacobian, q is
         *	  orthogonal (not stored), and r is upper triangular
         *	  with diagonal elements of nonincreasing magnitude.
         *	  column j of p is column ipvt(j) of the identity matrix.
         *
         *	qtf is an output array of length n which contains
         *	  the first n elements of the vector (q transpose)*fvec.
         *
         *	wa1, wa2, and wa3 are work arrays of length n.
         *
         *	wa4 is a work array of length m.
         *
         *   the following parameters are newly introduced in this C translation:
         *
         *      evaluate is the name of the subroutine which calculates the functions.
         *        a default implementation lm_evaluate_default is provided in lm_eval.c;
         *        alternatively, evaluate can be provided by a user calling program.
         *        it should be written as follows:
         *
         *        void evaluate ( double* par, int m_dat, double* fvec, 
         *                       void *data, int *info )
         *        {
         *           // for ( i=0; i<m_dat; ++i )
         *           //     calculate fvec[i] for given parameters par;
         *           // to stop the minimization, 
         *           //     set *info to a negative integer.
         *        }
         *
         *      printout is the name of the subroutine which nforms about fit progress.
         *        a default implementation lm_print_default is provided in lm_eval.c;
         *        alternatively, printout can be provided by a user calling program.
         *        it should be written as follows:
         *
         *        void printout ( int n_par, double* par, int m_dat, double* fvec, 
         *                       void *data, int iflag, int iter, int nfev )
         *        {
         *           // iflag : 0 (init) 1 (outer loop) 2(inner loop) -1(terminated)
         *           // iter  : outer loop counter
         *           // nfev  : number of calls to *evaluate
         *        }
         *
         *      data is an input pointer to an arbitrary structure that is passed to
         *        evaluate. typically, it contains experimental data to be fitted.
         *
         */
            int i, iter, j;
            double actred, delta, dirder, eps, fnorm, fnorm1, gnorm, par, pnorm,
                prered, ratio, step, sum, temp, temp1, temp2, temp3, xnorm;
            const double p1 = 0.1;
            const double p5 = 0.5;
            const double p25 = 0.25;     //if gain ratio is less than this decrease trust region
            const double p75 = 0.75;     //if gain ratio is higher than this increase trust region
            const double p0001 = 1.0e-4; //if gain ratio is greater than this, iteration is considered successful

            nfev  = 0; // function evaluation counter
            iter  = 1; // outer loop counter
            par   = 0; // levenberg-marquardt parameter 
            delta = 0; // just to prevent a warning (initialization within if-clause)
            xnorm = 0; // dito
                        
            eps = OptimizationMath.Sqrt(OptimizationMath.Max(epsfcn, LM_MACHEP)); // used in calculating the Jacobian by forward differences

        // *** check the input parameters for errors.

            if ( (n <= 0) || (m < n) || (ftol < 0.0)
	        || (xtol < 0.0) || (gtol < 0.0) || (maxfev <= 0) || (factor <= 0.0) )
            {
                info = 0; // invalid parameter
                return;
            }
            if ( mode == 2 )  /* scaling by diag[] */
            {
	        for ( j=0; j<n; j++ )  /* check for nonpositive elements */
                {
                    if ( diag[j] <= 0.0 )
                    {
                        info = 0; // invalid parameter
                        return;
                    }
                }	
            }

        // *** evaluate the function at the starting point and calculate its norm.

            info = 0;
            evaluate( x, m, fvec, data, ref info );
            printout( n, x, m, fvec, data, 0, 0, ++nfev );
            if ( info < 0 ) return;
            fnorm = lm_enorm(fvec, m);

        // *** the outer loop.

            do 
            {
                //calculate the jacobian matrix.
                for ( j=0; j<n; j++ )
                {
                    temp = x[j];
                    step = OptimizationMath.Max(eps,  eps*OptimizationMath.Abs(temp));
                    x[j] = temp + step;
                    step = x[j] - temp; //trick to reduce roundoff error, helps to reduce number of iterations
                    info = 0;
                    evaluate( x, m, wa4, data, ref info );
                    printout( n, x, m, wa4, data, 1, iter, ++nfev );
                    if ( info < 0 ) return;  // user requested break
                    x[j] = temp;
                    for ( i=0; i<m; i++ )
                        fjac[j*m+i] = (wa4[i] - fvec[i]) / step;
                }

                //compute the qr factorization of the jacobian.
                lm_qrfac( m, n, fjac, true, ipvt, wa1, wa2, wa3);

                //on the first iteration ... 
                if (iter == 1)
                {
                    if (mode != 2)
        //      ... scale according to the norms of the columns of the initial jacobian.
                    {
                        for ( j=0; j<n; j++ )
                        {
                            diag[j] = wa2[j];
                            if ( wa2[j] == 0.0 )
                                diag[j] = 1.0;
                        }
                    }

        //      ... calculate the norm of the scaled x and 
        //          initialize the step bound delta.

                    for ( j=0; j<n; j++ )
                        wa3[j] = diag[j] * x[j];

                    xnorm = lm_enorm(wa3, n);
                    delta = factor*xnorm;
                    if (delta == 0.0)
                        delta = factor;
                }

                //form (q transpose)*fvec and store the first n components in qtf.

                for ( i=0; i<m; i++ )
                    wa4[i] = fvec[i];

                for ( j=0; j<n; j++ )
                {
                    temp3 = fjac[j*m+j];
                    if (temp3 != 0.0)
                    {
                        sum = 0;
                        for ( i=j; i<m; i++ )
                            sum += fjac[j*m+i] * wa4[i];
                        temp = -sum / temp3;
                        for ( i=j; i<m; i++ )
                            wa4[i] += fjac[j*m+i] * temp;
                    }
                    fjac[j*m+j] = wa1[j];
                    qtf[j] = wa4[j];
                }

                //compute the norm of the scaled gradient and test for convergence.
                gnorm = 0;
                if ( fnorm != 0 )
                {
                    for ( j=0; j<n; j++ )
                    {
                        if ( wa2[ ipvt[j] ] == 0 ) continue;
                        
                        sum = 0.0;
                        for ( i=0; i<=j; i++ )
                            sum += fjac[j*m+i] * qtf[i] / fnorm;
                        gnorm = OptimizationMath.Max( gnorm, OptimizationMath.Abs(sum/wa2[ ipvt[j] ]) );
                    }
                }

                if ( gnorm <= gtol )
                {
                    info = 4;
                    return;
                }

                //rescale if necessary.
                if ( mode != 2 )
                {
                    for ( j=0; j<n; j++ )
                        diag[j] = OptimizationMath.Max(diag[j],wa2[j]);
                }

                //the inner loop.
                do {
                    //determine the levenberg-marquardt parameter.
                    lm_lmpar( n,fjac,m,ipvt,diag,qtf,delta,ref par,wa1,wa2,wa3,wa4 );

                    //store the direction p and x + p. calculate the norm of p.
                    for ( j=0; j<n; j++ )
                    {
                        wa1[j] = -wa1[j];
                        wa2[j] = x[j] + wa1[j];
                        wa3[j] = diag[j]*wa1[j];
                    }
                    pnorm = lm_enorm(wa3, n);

                    //on the first iteration, adjust the initial step bound.
                    if ( iter == 1 ) delta = OptimizationMath.Min(delta, pnorm);

                    //evaluate the function at x + p and calculate its norm.
                    info = 0;
                    evaluate( wa2, m, wa4, data, ref info );
                    printout( n, x, m, wa4, data, 2, iter, ++nfev );
                    if ( info < 0 ) return;  //user requested break

                    fnorm1 = lm_enorm(wa4, m);

                    //compute the scaled actual reduction.
                    if ( p1*fnorm1 < fnorm )
                        actred = 1 - (fnorm1 / fnorm) * (fnorm1 / fnorm);
                    else
                        actred = -1;

                    //compute the scaled predicted reduction and 
                    //the scaled directional derivative.
                    for ( j=0; j<n; j++ )
                    {
                        wa3[j] = 0;
                        for ( i=0; i<=j; i++ )
                            wa3[i] += fjac[j*m+i]*wa1[ ipvt[j] ];
                    }
                    temp1 = lm_enorm(wa3, n) / fnorm;
                    temp2 = OptimizationMath.Sqrt(par) * pnorm / fnorm;
                    prered = temp1 * temp1 + 2 * (temp2 * temp2);
                    dirder = -(temp1 * temp1 + temp2 * temp2);

                    //compute the ratio of the actual to the predicted reduction.
                    ratio = prered!=0.0 ? (actred/prered):0.0;

                    //update the step bound.
                    if (ratio <= p25)
                    {
                        if (actred >= 0.0)
                            temp = p5;
                        else
                            temp = p5*dirder/(dirder + p5*actred);
                        if ( p1*fnorm1 >= fnorm || temp < p1 )
                            temp = p1;
                        delta = temp * OptimizationMath.Min(delta,pnorm/p1);
                        par /= temp;
                    }
                    else if ( par == 0.0 || ratio >= p75 )
                    {
                        delta = pnorm/p5;
                        par *= p5;
                    }


                    //in case if iteration was successful . update x, fvec, and their norms.
                    if (ratio >= p0001)
                    {                        
                        for ( j=0; j<n; j++ )
                        {
                            x[j] = wa2[j];
                            wa2[j] = diag[j]*x[j];
                        }
                        for ( i=0; i<m; i++ )
                            fvec[i] = wa4[i];
                        xnorm = lm_enorm(wa2, n);
                        fnorm = fnorm1;
                        iter++;
                    }

                    //tests for convergence (info = 1, 2, or 3 )
                    info = 0; // do not terminate (unless overwritten by nonzero value)
                    if ( OptimizationMath.Abs(actred) <= ftol && prered <= ftol && p5*ratio <= 1 )
                        info = 1;
                    if (delta <= xtol*xnorm)
                    {
                        if (info == 1)
                            info = 3;
                        else
                            info = 2;                        
                    }
                    if ( info != 0)
                        return;

                    // tests for termination and stringent tolerances.
                    if (nfev >= maxfev)
                        info = 5;
                    if (OptimizationMath.Abs(actred) <= LM_MACHEP && prered <= LM_MACHEP && p5*ratio <= 1 )
                        info = 6;
                    if (delta <= LM_MACHEP*xnorm)
                        info = 7;
                    if (gnorm <= LM_MACHEP)
                        info = 8;
                    if (info != 0)
                        return;

                    //end of the inner loop. repeat if iteration unsuccessful.
                } while (ratio < p0001);
            } while (true);        	
        }


        /*
         *     this subroutine uses householder transformations with column
         *     pivoting (optional) to compute a qr factorization of the
         *     m by n matrix a. that is, qrfac determines an orthogonal
         *     matrix q, a permutation matrix p, and an upper trapezoidal
         *     matrix r with diagonal elements of nonincreasing magnitude,
         *     such that a*p = q*r. the householder transformation for
         *     column k, k = 1,2,...,min(m,n), is of the form
         *
         *			    t
         *	    i - (1/u(k))*u*u
         *
         *     where u has 0.s in the first k-1 positions. the form of
         *     this transformation and the method of pivoting first
         *     appeared in the corresponding linpack subroutine.
         *
         *     parameters:
         *
         *	m is a positive integer input variable set to the number
         *	  of rows of a.
         *
         *	n is a positive integer input variable set to the number
         *	  of columns of a.
         *
         *	a is an m by n array. on input a contains the matrix for
         *	  which the qr factorization is to be computed. on output
         *	  the strict upper trapezoidal part of a contains the strict
         *	  upper trapezoidal part of r, and the lower trapezoidal
         *	  part of a contains a factored form of q (the non-trivial
         *	  elements of the u vectors described above).
         *
         *	pivot is a logical input variable. if pivot is set true,
         *	  then column pivoting is enforced. if pivot is set false,
         *	  then no column pivoting is done.
         *
         *	ipvt is an integer output array of length lipvt. ipvt
         *	  defines the permutation matrix p such that a*p = q*r.
         *	  column j of p is column ipvt(j) of the identity matrix.
         *	  if pivot is false, ipvt is not referenced.
         *
         *	rdiag is an output array of length n which contains the
         *	  diagonal elements of r.
         *
         *	acnorm is an output array of length n which contains the
         *	  norms of the corresponding columns of the input matrix a.
         *	  if this information is not needed, then acnorm can coincide
         *	  with rdiag.
         *
         *	wa is a work array of length n. if pivot is false, then wa
         *	  can coincide with rdiag.
         *
         */
        
        private void lm_qrfac(int m, int n, double[] a, bool pivot, int[] ipvt,
                   double[] rdiag, double[] acnorm, double[] wa)
        {
            int i, j, k, kmax, minmn;
            double ajnorm, sum, temp;
            const double p05 = 0.05;

        // *** compute the initial column norms and initialize several arrays.

            for ( j=0; j<n; j++ )
            {
	        acnorm[j] = lm_enorm(m, a, j*m);
	        rdiag[j] = acnorm[j];
	        wa[j] = rdiag[j];
	        if (pivot)
                    ipvt[j] = j;
            }        

            // *** reduce a to r with householder transformations.
            minmn = OptimizationMath.Min(m,n);
            for ( j=0; j<minmn; j++ )
            {
                if (pivot)
                {
                    // *** bring the column of largest norm into the pivot position.
                    kmax = j;
                    for (k = j + 1; k < n; k++)
                        if (rdiag[k] > rdiag[kmax])
                            kmax = k;
                    if (kmax != j)
                    {
                        for (i = 0; i < m; i++)
                        {
                            temp = a[j * m + i];
                            a[j * m + i] = a[kmax * m + i];
                            a[kmax * m + i] = temp;
                        }
                        rdiag[kmax] = rdiag[j];
                        wa[kmax] = wa[j];
                        k = ipvt[j];
                        ipvt[j] = ipvt[kmax];
                        ipvt[kmax] = k;
                    }
                }
            

            // *** compute the Householder transformation to reduce the
            //     j-th column of a to a multiple of the j-th unit vector.

                ajnorm = lm_enorm(m - j, a, j * m + j);
                if (ajnorm == 0.0)
                {
                    rdiag[j] = 0;
                    continue;
                }

                if (a[j*m+j] < 0.0)
                    ajnorm = -ajnorm;
                for ( i=j; i<m; i++ )
                    a[j*m+i] /= ajnorm;
                a[j*m+j] += 1;

        // *** apply the transformation to the remaining columns
        //     and update the norms.

                for ( k=j+1; k<n; k++ )
                {
                    sum = 0;

                    for ( i=j; i<m; i++ )
                        sum += a[j*m+i]*a[k*m+i];

                    temp = sum/a[j+m*j];

                    for ( i=j; i<m; i++ )
                        a[k*m+i] -= temp * a[j*m+i];

                    if ( pivot && rdiag[k] != 0.0 )
                    {
                        temp = a[m*k+j]/rdiag[k];
                        temp = OptimizationMath.Max( 0.0, 1-temp*temp );
                        rdiag[k] *= OptimizationMath.Sqrt(temp);
                        temp = rdiag[k]/wa[k];
                        if (p05 * (temp*temp) <= LM_MACHEP)
                        {
                            rdiag[k] = lm_enorm(m - j - 1, a, m * k + j + 1);
                            wa[k] = rdiag[k];
                        }
                    }
                }

	        rdiag[j] = -ajnorm;
            }
        }



        private void lm_qrsolv(int n, double[] r, int ldr, int[] ipvt, double[] diag,
              double[] qtb, double[] x, double[] sdiag, double[] wa)
        {
        /*
         *     given an m by n matrix a, an n by n diagonal matrix d,
         *     and an m-vector b, the problem is to determine an x which
         *     solves the system
         *
         *	    a*x = b ,	  d*x = 0 ,
         *
         *     in the least squares sense.
         *
         *     this subroutine completes the solution of the problem
         *     if it is provided with the necessary information from the
         *     qr factorization, with column pivoting, of a. that is, if
         *     a*p = q*r, where p is a permutation matrix, q has orthogonal
         *     columns, and r is an upper triangular matrix with diagonal
         *     elements of nonincreasing magnitude, then qrsolv expects
         *     the full upper triangle of r, the permutation matrix p,
         *     and the first n components of (q transpose)*b. the system
         *     a*x = b, d*x = 0, is then equivalent to
         *
         *		   t	   t
         *	    r*z = q *b ,  p *d*p*z = 0 ,
         *
         *     where x = p*z. if this system does not have full rank,
         *     then a least squares solution is obtained. on output qrsolv
         *     also provides an upper triangular matrix s such that
         *
         *	     t	 t		 t
         *	    p *(a *a + d*d)*p = s *s .
         *
         *     s is computed within qrsolv and may be of separate interest.
         *
         *     parameters
         *
         *	n is a positive integer input variable set to the order of r.
         *
         *	r is an n by n array. on input the full upper triangle
         *	  must contain the full upper triangle of the matrix r.
         *	  on output the full upper triangle is unaltered, and the
         *	  strict lower triangle contains the strict upper triangle
         *	  (transposed) of the upper triangular matrix s.
         *
         *	ldr is a positive integer input variable not less than n
         *	  which specifies the leading dimension of the array r.
         *
         *	ipvt is an integer input array of length n which defines the
         *	  permutation matrix p such that a*p = q*r. column j of p
         *	  is column ipvt(j) of the identity matrix.
         *
         *	diag is an input array of length n which must contain the
         *	  diagonal elements of the matrix d.
         *
         *	qtb is an input array of length n which must contain the first
         *	  n elements of the vector (q transpose)*b.
         *
         *	x is an output array of length n which contains the least
         *	  squares solution of the system a*x = b, d*x = 0.
         *
         *	sdiag is an output array of length n which contains the
         *	  diagonal elements of the upper triangular matrix s.
         *
         *	wa is a work array of length n.
         *
         */
            int i, kk, j, k, nsing;
            double qtbpj, sum, temp;
            double sin, cos, tan, cotan; // these are local variables, not functions
            const double p25 = 0.25;
            const double p5 = 0.5;

        // *** copy r and (q transpose)*b to preserve input and initialize s.
        //     in particular, save the diagonal elements of r in x.

            for ( j=0; j<n; j++ )
            {
	        for ( i=j; i<n; i++ )
                    r[j*ldr+i] = r[i*ldr+j];
	        x[j] = r[j*ldr+j];
	        wa[j] = qtb[j];
            }

        // *** eliminate the diagonal matrix d using a givens rotation.

            for ( j=0; j<n; j++ )
            {

        // ***	 prepare the row of d to be eliminated, locating the
        // 	 diagonal element using p from the qr factorization.

                if (diag[ipvt[j]] != 0.0)
                {
                    for (k = j; k < n; k++)
                        sdiag[k] = 0.0;
                    sdiag[j] = diag[ipvt[j]];

                    // ***	 the transformations to eliminate the row of d
                    //	 modify only a single element of (q transpose)*b
                    //	 beyond the first n, which is initially 0..

                    qtbpj = 0.0;
                    for (k = j; k < n; k++)
                    {

                        //	    determine a givens rotation which eliminates the
                        //	    appropriate element in the current row of d.

                        if (sdiag[k] == 0.0)
                            continue;
                        kk = k + ldr * k; // <! keep this shorthand !>
                        if (OptimizationMath.Abs(r[kk]) < OptimizationMath.Abs(sdiag[k]))
                        {
                            cotan = r[kk] / sdiag[k];
                            sin = p5 / OptimizationMath.Sqrt(p25 + p25 * (cotan * cotan));
                            cos = sin * cotan;
                        }
                        else
                        {
                            tan = sdiag[k] / r[kk];
                            cos = p5 / OptimizationMath.Sqrt(p25 + p25 * (tan * tan));
                            sin = cos * tan;
                        }

                        // ***	    compute the modified diagonal element of r and
                        //	    the modified element of ((q transpose)*b,0).

                        r[kk] = cos * r[kk] + sin * sdiag[k];
                        temp = cos * wa[k] + sin * qtbpj;
                        qtbpj = -sin * wa[k] + cos * qtbpj;
                        wa[k] = temp;

                        // *** accumulate the tranformation in the row of s.

                        for (i = k + 1; i < n; i++)
                        {
                            temp = cos * r[k * ldr + i] + sin * sdiag[i];
                            sdiag[i] = -sin * r[k * ldr + i] + cos * sdiag[i];
                            r[k * ldr + i] = temp;
                        }
                    }
                }            

        // *** store the diagonal element of s and restore
        //     the corresponding diagonal element of r.

	        sdiag[j] = r[j*ldr+j];
	        r[j*ldr+j] = x[j];
            }

        // *** solve the triangular system for z. if the system is
        //     singular, then obtain a least squares solution.

            nsing = n;
            for ( j=0; j<n; j++ )
            {
	        if ( sdiag[j] == 0.0 && nsing == n )
                    nsing = j;
	        if (nsing < n)
                    wa[j] = 0;
            }

            for ( j=nsing-1; j>=0; j-- )
            {
	        sum = 0;
                for ( i=j+1; i<nsing; i++ )
                    sum += r[j*ldr+i]*wa[i];
	        wa[j] = (wa[j] - sum)/sdiag[j];
            }

        // *** permute the components of z back to components of x.

            for ( j=0; j<n; j++ )
	        x[ ipvt[j] ] = wa[j];
        }


        private double lm_enorm(int n, double[] x, int start)
        {
            double scale = 0.0;
            double sum = 1.0;

            for (int i = start; i < n + start; i++)
            {
                double absoluteValue = OptimizationMath.Abs(x[i]);
                if (double.IsNaN(absoluteValue))
                    return double.NaN;
                if (double.IsInfinity(absoluteValue))
                    return double.PositiveInfinity;
                if (absoluteValue == 0.0)
                    continue;

                if (scale < absoluteValue)
                {
                    double ratio = scale / absoluteValue;
                    sum = 1.0 + sum * ratio * ratio;
                    scale = absoluteValue;
                }
                else
                {
                    double ratio = absoluteValue / scale;
                    sum += ratio * ratio;
                }
            }

            return scale == 0.0 ? 0.0 : scale * OptimizationMath.Sqrt(sum);
        }

        private double lm_enorm(double[] x, int n)
        {
            return lm_enorm(n, x, 0);
        }


         /*    given an m by n matrix a, an n by n nonsingular diagonal
         *     matrix d, an m-vector b, and a positive number delta,
         *     the problem is to determine a value for the parameter
         *     par such that if x solves the system
         *
         *	    a*x = b ,	  sqrt(par)*d*x = 0 ,
         *
         *     in the least squares sense, and dxnorm is the euclidean
         *     norm of d*x, then either par is 0. and
         *
         *	    (dxnorm-delta) .le. 0.1*delta ,
         *
         *     or par is positive and
         *
         *	    abs(dxnorm-delta) .le. 0.1*delta .
         *
         *     this subroutine completes the solution of the problem
         *     if it is provided with the necessary information from the
         *     qr factorization, with column pivoting, of a. that is, if
         *     a*p = q*r, where p is a permutation matrix, q has orthogonal
         *     columns, and r is an upper triangular matrix with diagonal
         *     elements of nonincreasing magnitude, then lmpar expects
         *     the full upper triangle of r, the permutation matrix p,
         *     and the first n components of (q transpose)*b. on output
         *     lmpar also provides an upper triangular matrix s such that
         *
         *	     t	 t		     t
         *	    p *(a *a + par*d*d)*p = s *s .
         *
         *     s is employed within lmpar and may be of separate interest.
         *
         *     only a few iterations are generally needed for convergence
         *     of the algorithm. if, however, the limit of 10 iterations
         *     is reached, then the output par will contain the best
         *     value obtained so far.
         *
         *     parameters:
         *
         *	n is a positive integer input variable set to the order of r.
         *
         *	r is an n by n array. on input the full upper triangle
         *	  must contain the full upper triangle of the matrix r.
         *	  on output the full upper triangle is unaltered, and the
         *	  strict lower triangle contains the strict upper triangle
         *	  (transposed) of the upper triangular matrix s.
         *
         *	ldr is a positive integer input variable not less than n
         *	  which specifies the leading dimension of the array r.
         *
         *	ipvt is an integer input array of length n which defines the
         *	  permutation matrix p such that a*p = q*r. column j of p
         *	  is column ipvt(j) of the identity matrix.
         *
         *	diag is an input array of length n which must contain the
         *	  diagonal elements of the matrix d.
         *
         *	qtb is an input array of length n which must contain the first
         *	  n elements of the vector (q transpose)*b.
         *
         *	delta is a positive input variable which specifies an upper
         *	  bound on the euclidean norm of d*x.
         *
         *	par is a nonnegative variable. on input par contains an
         *	  initial estimate of the levenberg-marquardt parameter.
         *	  on output par contains the final estimate.
         *
         *	x is an output array of length n which contains the least
         *	  squares solution of the system a*x = b, sqrt(par)*d*x = 0,
         *	  for the output par.
         *
         *	sdiag is an output array of length n which contains the
         *	  diagonal elements of the upper triangular matrix s.
         *
         *	wa1 and wa2 are work arrays of length n.
         *
         */
            private void lm_lmpar(int n, double[] r, int ldr, int[] ipvt, double[] diag, double[] qtb,
                      double delta, ref double par, double[] x, double[] sdiag,
                      double[] wa1, double[] wa2)
        {
            int i, iter, j, nsing;
            double dxnorm, fp, fp_old, gnorm, parc, parl, paru;
            double sum, temp;
            const double p1 = 0.1;
            const double p001 = 0.001;

            //compute and store in x the gauss-newton direction. if the
            //jacobian is rank-deficient, obtain a least squares solution.

            nsing = n;
            for ( j=0; j<n; j++ )
            {
	        wa1[j] = qtb[j];
	        if ( r[j*ldr+j] == 0 && nsing == n )
                    nsing = j;
	        if (nsing < n)
                    wa1[j] = 0;
            }

            for ( j=nsing-1; j>=0; j-- )
            {
                wa1[j] = wa1[j]/r[j+ldr*j];
                temp = wa1[j];
                for ( i=0; i<j; i++ )
                    wa1[i] -= r[j*ldr+i]*temp;
            }

            for ( j=0; j<n; j++ )
	        x[ ipvt[j] ] = wa1[j];

        // *** initialize the iteration counter.
        //     evaluate the function at the origin, and test
        //     for acceptance of the gauss-newton direction.

            iter = 1;
            for ( j=0; j<n; j++ )
	        wa2[j] = diag[j]*x[j];
            dxnorm = lm_enorm(wa2,n);
            fp = dxnorm - delta;
            if (fp <= p1*delta)
            {
                par = 0;
                return;
            }

        // *** if the jacobian is not rank deficient, the newton
        //     step provides a lower bound, parl, for the 0. of
        //     the function. otherwise set this bound to 0..

            parl = 0;
            if (nsing >= n)
            {
                for ( j=0; j<n; j++ )
                    wa1[j] = diag[ ipvt[j] ] * wa2[ ipvt[j] ] / dxnorm;

	            for ( j=0; j<n; j++ )
                {
                    sum = 0.0;
                    for ( i=0; i<j; i++ )
                        sum += r[j*ldr+i]*wa1[i];
                    wa1[j] = (wa1[j] - sum)/r[j+ldr*j];
                }
                temp = lm_enorm(wa1, n);
	            parl = fp/delta/temp/temp;
            }

        // *** calculate an upper bound, paru, for the 0. of the function.

            for ( j=0; j<n; j++ )
            {
	            sum = 0;
	            for ( i=0; i<=j; i++ )
                        sum += r[j*ldr+i]*qtb[i];
	            wa1[j] = sum/diag[ ipvt[j] ];
            }
            gnorm = lm_enorm(wa1, n);
            paru = gnorm/delta;
            if (paru == 0.0)
	        paru = LM_DWARF/OptimizationMath.Min(delta,p1);

        // *** if the input par lies outside of the interval (parl,paru),
        //     set par to the closer endpoint.

            par = OptimizationMath.Max(par, parl);
            par = OptimizationMath.Min(par, paru);
            if ( par == 0.0)
                par = gnorm/dxnorm;

        // *** iterate.

            for ( ; ; iter++ ) {

        // *** evaluate the function at the current value of par.

                if ( par == 0.0)
                    par = OptimizationMath.Max(LM_DWARF, p001 * paru);
                temp = OptimizationMath.Sqrt(par);
                for ( j=0; j<n; j++ )
                    wa1[j] = temp*diag[j];
                lm_qrsolv( n, r, ldr, ipvt, wa1, qtb, x, sdiag, wa2);
                for ( j=0; j<n; j++ )
                    wa2[j] = diag[j]*x[j];
                dxnorm = lm_enorm(wa2, n);
                fp_old = fp;
                fp = dxnorm - delta;

        // ***	 if the function is small enough, accept the current value
        //	 of par. also test for the exceptional cases where parl
        //	 is 0. or the number of iterations has reached 10.

                if ( OptimizationMath.Abs(fp) <= p1*delta
                     || (parl == 0.0 && fp <= fp_old && fp_old < 0.0)
                     || iter == 10 )
                    break; // the only exit from this loop

        // *** compute the Newton correction.

                for ( j=0; j<n; j++ )
                    wa1[j] = diag[ ipvt[j] ] * wa2[ ipvt[j] ] / dxnorm;

                for ( j=0; j<n; j++ )
                {
                    wa1[j] = wa1[j]/sdiag[j];
                    for ( i=j+1; i<n; i++ )
                        wa1[i] -= r[j*ldr+i]*wa1[j];
                }
                temp = lm_enorm(wa1,n);
                parc = fp/delta/temp/temp;

        // *** depending on the sign of the function, update parl or paru.

                if (fp > 0)
                    parl = OptimizationMath.Max(parl, par);
                else if (fp < 0)
                    paru = OptimizationMath.Min(paru, par);
                // the case fp==0 is precluded by the break condition 

                // *** compute an improved estimate for par.
                par = OptimizationMath.Max(parl, par + parc);
            }
        }
    }
}
