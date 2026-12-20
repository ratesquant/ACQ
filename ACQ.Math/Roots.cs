using System;
using System.Collections.Generic;
using System.Text;

using static System.Math;

namespace ACQ.Math.Roots
{
    //One dimensional Root-Finding   
    /// 1. |a - b| < AbsTol + RelTol min(|a|,|b|)
    /// 2. |x_1 - x_0| < AbsTol + RelTol |x_1|
    /// 3. |f| < AbsTol 
    public enum ConvergenceTest { Interval, Delta, Residual};
    public enum RootAlgorithm { Bisection, FalsePosition, Brent, Secant, Ridders, Steffenson };
    public delegate double obj_function(double x);

    public class IterationResults
    {
        public IterationResults(int nIterations, double x_lower, double x_upper, double root, double f_res)
        {
            m_nIterations = nIterations;
            m_x_lower     = x_lower;
            m_x_upper     = x_upper;
            m_root        = root;
            m_f_res       = f_res;
        }
        int m_nIterations;
        double m_x_lower;
        double m_x_upper;
        double m_root;
        double m_f_res;

        public int Iterations
        {
            get { return m_nIterations; }
        }

        public double Residual
        {
            get { return m_f_res; }
        }
        public double Root
        {
            get { return m_root; }
        }
        public double LeftBracket
        {
            get { return m_x_lower; }
        }
        public double RightBracket
        {
            get { return m_x_upper; }
        }
    }

    public class Root
    {
        public static double Find(obj_function funct, double x_lower, double x_upper)
        {
            return Find(funct, x_lower, x_upper, RootAlgorithm.Brent).Root;
        }
        public static IterationResults Find(obj_function funct, double x_lower, double x_upper, RootAlgorithm algorithm)
        {
            RootBase root;

            switch (algorithm)
            {
                case RootAlgorithm.Bisection: 
                    root = new Bisection();
                    break;
                case RootAlgorithm.Brent:
                    root = new Brent();
                    break;
                case RootAlgorithm.FalsePosition:
                    root = new FalsePosition();
                    break;
                case RootAlgorithm.Secant:
                    root = new Secant();
                    break;
                case RootAlgorithm.Ridders:
                    root = new Ridders();
                    break;
                case RootAlgorithm.Steffenson:
                    root = new Steffenson();
                    break;
                default: 
                    root = new Brent();
                    break;
            }
            return root.Solve(funct, x_lower, x_upper);
        }
    }
    public abstract class RootBase
    {
        protected int m_nMaxIt;
        protected double m_dAbsTol;
        protected double m_dRelTol;       
        protected ConvergenceTest m_ConvTest;

        protected RootBase(double AbsTol, double RelTol, ConvergenceTest ConvTest, int MaxIt)
        {
            if (RelTol < 0.0)
                throw new ArgumentException("Root: relative tolerance is negative");

            if (AbsTol < 0.0)
                throw new ArgumentException("Root: absolute tolerance is negative");

            if (MaxIt < 0)
                throw new ArgumentException("Root: maximum number of iterations is negative");                

            m_nMaxIt  = MaxIt;
            m_dAbsTol = AbsTol;
            m_dRelTol = RelTol;
            m_ConvTest = ConvTest; 
        }

        protected RootBase()
        {
            m_nMaxIt   = 100;
            m_dAbsTol  = 1e-8;
            m_dRelTol  = 1e-6;
            m_ConvTest = ConvergenceTest.Delta;
        }

        protected static double Midpoint(double left, double right)
        {
            return 0.5 * left + 0.5 * right;
        }

        protected bool CheckConvergence(double f, double xl, double xu, double x1, double x0)
        {
            //check these first to avoid round-off error problems
            if (f == 0 || x1 == x0 || xl == xu) return true;            

            switch(m_ConvTest)
            {
                case ConvergenceTest.Interval: return (Abs(xl - xu) < m_dAbsTol + m_dRelTol * Min(Abs(xl), Abs(xu)));
                case ConvergenceTest.Residual: return (Abs(f) < m_dAbsTol);
                case ConvergenceTest.Delta: return (Abs(x1 - x0) < m_dAbsTol + m_dRelTol * Abs(x1));
                default: return (Abs(f) < m_dAbsTol);
            }            
        }
        public abstract IterationResults Solve(obj_function funct, double x_lower, double x_upper);
        public double SolveSimple(obj_function funct, double x_lower, double x_upper)
        {
            return Solve(funct, x_lower, x_upper).Root;
        }
     }

    public class Bisection : RootBase 
    {
        public Bisection(double AbsTol, double RelTol, ConvergenceTest ConvTest, int MaxIt) : base(AbsTol, RelTol, ConvTest, MaxIt) { }
        public Bisection() : base() { }

        public override IterationResults Solve(obj_function funct, double x_lower, double x_upper)
        {
            int nIteration = 0;
            double root;
            double f_lo, f_up, f_mid;            
            double x_lo, x_up, x_mid;

            x_lo = x_lower;
            x_up = x_upper;            

            f_lo = funct(x_lo);
            f_up = funct(x_up);            

            if ((f_lo < 0.0 && f_up < 0.0) || (f_lo > 0.0 && f_up > 0.0))
            {
                throw new Exception("Bisection: root is not bracketed");
            }

            if (f_lo == 0.0) return new IterationResults(nIteration, x_lo, x_lo, x_lo, f_lo);
            if (f_up == 0.0) return new IterationResults(nIteration, x_up, x_up, x_up, f_up);

            root = Midpoint(x_lo, x_up);
            do
            {
                nIteration++;                

                x_mid = root;
                f_mid = funct(x_mid);

                if (f_mid == 0.0) return new IterationResults(nIteration, x_lo, x_up, x_mid, f_mid);
                
                if ((f_lo > 0.0 && f_mid < 0.0) || (f_lo < 0.0 && f_mid > 0.0))
                {
                    x_up = x_mid;
                    f_up = f_mid;
                }
                else
                {
                    x_lo = x_mid;
                    f_lo = f_mid;
                }
                root = Midpoint(x_lo, x_up);

            } while (nIteration < m_nMaxIt && !CheckConvergence(f_mid, x_lo, x_up, root, x_mid));

            return new IterationResults(nIteration, x_lo, x_up, root, f_mid);
        }
    }

    public class FalsePosition : RootBase
    {
        public FalsePosition(double AbsTol, double RelTol, ConvergenceTest ConvTest, int MaxIt) : base(AbsTol, RelTol, ConvTest, MaxIt) { }
        public FalsePosition() : base() { }

        public override IterationResults Solve(obj_function funct, double x_lower, double x_upper)
        {
            int nIteration = 0;
            double root;
            double f_lo, f_up, f_pos;
            double x_lo, x_up, x_pos;
            int side = 0;

            x_lo = x_lower;
            x_up = x_upper;

            f_lo = funct(x_lo);
            f_up = funct(x_up);

            if ((f_lo < 0.0 && f_up < 0.0) || (f_lo > 0.0 && f_up > 0.0))
            {
                throw new Exception("FalsePosition: root is not bracketed");
            }

            if (f_lo == 0.0) return new IterationResults(nIteration, x_lo, x_lo, x_lo, f_lo);
            if (f_up == 0.0) return new IterationResults(nIteration, x_up, x_up, x_up, f_up);

            root = x_up - (f_up * (x_up - x_lo) / (f_up - f_lo));
            do
            {
                nIteration++;
                
                x_pos = root;
                f_pos = funct(x_pos);

                if (f_pos == 0.0) return new IterationResults(nIteration, x_pos, x_pos, x_pos, f_pos);

                if ((f_lo > 0.0 && f_pos < 0.0) || (f_lo < 0.0 && f_pos > 0.0))
                {                    
                    x_up = x_pos;
                    f_up = f_pos;                    
                    if (side == -1) f_lo = 0.5 * f_lo;
                    side = -1;
                }
                else
                {                    
                    x_lo = x_pos;
                    f_lo = f_pos;                                        
                    if (side == 1) f_up = 0.5 * f_up;
                    side = 1;
                }
                root = x_up - (f_up * (x_up - x_lo) / (f_up - f_lo));
                
            } while (nIteration < m_nMaxIt && !CheckConvergence(f_pos, x_lo, x_up, root, x_pos));

            return new IterationResults(nIteration, x_lo, x_up, root, f_pos);
        }
    }
    
    public class Brent : RootBase
    {
        public Brent(double AbsTol, double RelTol, ConvergenceTest ConvTest, int MaxIt) : base(AbsTol, RelTol, ConvTest, MaxIt) { }
        public Brent() : base() { }

        public override IterationResults Solve(obj_function funct, double x_lower, double x_upper)
        {
            if (funct == null)
                throw new ArgumentNullException("funct");

            int nIteration = 0;
            double left = x_lower;
            double right = x_upper;
            double fLeft = funct(left);
            double fRight = funct(right);

            if (Double.IsNaN(fLeft) || Double.IsNaN(fRight))
                throw new ArgumentException("Brent: function values must not be NaN");
            if ((fLeft < 0.0 && fRight < 0.0) || (fLeft > 0.0 && fRight > 0.0))
                throw new Exception("Brent: root is not bracketed");

            if (fLeft == 0.0)
                return new IterationResults(nIteration, left, left, left, fLeft);
            if (fRight == 0.0)
                return new IterationResults(nIteration, right, right, right, fRight);

            double best = left;
            double fBest = fLeft;
            if (Abs(fRight) < Abs(fLeft))
            {
                best = right;
                fBest = fRight;
            }

            do
            {
                nIteration++;

                double candidate;
                if (fLeft != fRight)
                {
                    candidate = (left * fRight - right * fLeft) / (fRight - fLeft);
                }
                else
                {
                    candidate = Midpoint(left, right);
                }

                double tol = m_dAbsTol + m_dRelTol * Abs(candidate);
                double minCandidate = left + 0.1 * (right - left);
                double maxCandidate = right - 0.1 * (right - left);
                if (candidate <= left || candidate >= right ||
                    candidate < minCandidate || candidate > maxCandidate)
                {
                    candidate = Midpoint(left, right);
                }

                double fCandidate = funct(candidate);
                if (Abs(fCandidate) < Abs(fBest))
                {
                    best = candidate;
                    fBest = fCandidate;
                }

                if (fCandidate == 0.0)
                {
                    return new IterationResults(nIteration, candidate, candidate, candidate, fCandidate);
                }

                if ((fLeft < 0.0 && fCandidate < 0.0) || (fLeft > 0.0 && fCandidate > 0.0))
                {
                    left = candidate;
                    fLeft = fCandidate;
                }
                else
                {
                    right = candidate;
                    fRight = fCandidate;
                }

                double bracketWidth = Abs(right - left);
                if (fBest == 0.0 || bracketWidth <= tol || Abs(fBest) <= m_dAbsTol)
                {
                    return new IterationResults(nIteration, left, right, best, fBest);
                }

            } while (nIteration < m_nMaxIt);

            return new IterationResults(nIteration, left, right, best, fBest);
        }
    }
    
    public class Secant : RootBase
    {
        public Secant(double AbsTol, double RelTol, ConvergenceTest ConvTest, int MaxIt) : base(AbsTol, RelTol, ConvTest, MaxIt) { }
        public Secant() : base() { }

        public override IterationResults Solve(obj_function funct, double x_lower, double x_upper)
        {
            int nIteration = 0;
            double root;
            double f_lo, f_up;
            double x_lo, x_up;
            double x, x_new;
            double f, df, df_new, f_new;

            if (funct == null)
                throw new ArgumentNullException("funct");

            x_lo = x_lower;
            x_up = x_upper;

            if (x_lo == x_up)
                throw new ArgumentException("Secant: endpoints must be distinct", "x_lower");

            f_lo = funct(x_lo);
            f_up = funct(x_up);

            if (f_lo == 0.0) return new IterationResults(nIteration, x_lo, x_lo, x_lo, f_lo);
            if (f_up == 0.0) return new IterationResults(nIteration, x_up, x_up, x_up, f_up);

            if (Abs(f_lo) < Abs(f_up))
            {
                root = x_lo;
                f = f_lo;
            }
            else
            {
                root = x_up;
                f = f_up;
            }

            df = (f_lo - f_up) / (x_lo - x_up);
            do
            {
                nIteration++;

                x = root;
                x_new = x - (f / df);

                f_new = funct(x_new);
                if (x_new == x)
                {
                    if (x_new < x_lo) x_lo = x_new;
                    else if (x_new > x_up) x_up = x_new;
                    return new IterationResults(nIteration, x_lo, x_up, x_new, f_new);
                }
                df_new = (f_new - f) / (x_new - x);

                root = x_new;
                f = f_new;
                df = df_new;

                if (x_new < x)
                {
                    x_lo = x_new;
                    x_up = x;
                }
                else
                {
                    x_lo = x;
                    x_up = x_new;
                }
            } while (nIteration < m_nMaxIt && !CheckConvergence(f_new, x_lo, x_up, root, x));

            return new IterationResults(nIteration, x_lo, x_up, root, f_new);
        }
    }

    public class Ridders : RootBase
    {
        public Ridders(double AbsTol, double RelTol, ConvergenceTest ConvTest, int MaxIt) : base(AbsTol, RelTol, ConvTest, MaxIt) { }
        public Ridders() : base() { }
        
        double SIGN(double a, double b)
        {
            return b >= 0 ? (a >= 0 ? a : -a) : (a >= 0 ? -a : a);
        }

        public override IterationResults Solve(obj_function funct, double x_lower, double x_upper)
        {
            int nIteration = 0;
            double root;
            double f_lo, f_up, f_mid;
            double x_lo, x_up, x_mid;
            double s, x_new, f_new;


            if (funct == null)
                throw new ArgumentNullException("funct");

            x_lo = x_lower;
            x_up = x_upper;

            f_lo = funct(x_lo);
            f_up = funct(x_up);

            if ((f_lo < 0.0 && f_up < 0.0) || (f_lo > 0.0 && f_up > 0.0))
            {
                throw new Exception("Ridders: root is not bracketed");
            }

            if (f_lo == 0.0) return new IterationResults(nIteration, x_lo, x_lo, x_lo, f_lo);
            if (f_up == 0.0) return new IterationResults(nIteration, x_up, x_up, x_up, f_up);
            
            do
            {
                nIteration++;

                x_mid = Midpoint(x_lo, x_up);
                f_mid = funct(x_mid);

                double discriminant = f_mid * f_mid - f_lo * f_up;
                if (Double.IsNaN(discriminant) || discriminant < 0.0)
                {
                    throw new InvalidOperationException("Ridders: invalid interpolation discriminant");
                }

                s = Sqrt(discriminant);

                if (s == 0.0) return new IterationResults(nIteration, x_lo, x_up, x_mid, f_mid);

                x_new = x_mid + (x_mid - x_lo) * ((f_lo >= f_up ? 1.0 : -1.0) * f_mid / s);

                root = x_new;
                f_new = funct(root);

                if (f_new == 0.0) return new IterationResults(nIteration, x_lo, x_up, root, f_new);

                if (SIGN(f_mid, f_new) != f_mid)
                {
                    x_lo = x_mid;
                    f_lo = f_mid;
                    x_up = root;
                    f_up = f_new;
                }
                else if(SIGN(f_lo,f_new) != f_lo)
                {
                    x_up = root;
                    f_up = f_new;
                }
                else if (SIGN(f_up, f_new) != f_up)
                {
                    x_lo = root;
                    f_lo = f_new;
                }
                else
                {
                    throw new Exception("Ridders: root is not bracketed");
                }               

            } while (nIteration < m_nMaxIt && !CheckConvergence(f_new, x_lo, x_up, root, x_mid));

            return new IterationResults(nIteration, x_lo, x_up, root, f_new);
        }
    }

    public class Steffenson : RootBase
    {
        public Steffenson(double AbsTol, double RelTol, ConvergenceTest ConvTest, int MaxIt) : base(AbsTol, RelTol, ConvTest, MaxIt) { }
        public Steffenson() : base() { }

        public override IterationResults Solve(obj_function funct, double x_lower, double x_upper)
        {
            int nIteration = 0;
            double root;
            double f_lo, f_up;
            double x_lo, x_up;
            double x, x_new, x_prev;
            double f, df, df_new, f_new;

            if (funct == null)
                throw new ArgumentNullException("funct");

            x_lo = x_lower;
            x_up = x_upper;

            if (x_lo == x_up)
                throw new ArgumentException("Steffenson: endpoints must be distinct", "x_lower");

            f_lo = funct(x_lo);
            f_up = funct(x_up);

            if (f_lo == 0.0) return new IterationResults(nIteration, x_lo, x_lo, x_lo, f_lo);
            if (f_up == 0.0) return new IterationResults(nIteration, x_up, x_up, x_up, f_up);

            if (Abs(f_lo) < Abs(f_up))
            {
                root = x_lo;                
                f = f_lo;
            }
            else
            {
                root = x_up;                
                f = f_up;
            }

            x = root;

            df = (f_lo - f_up) / (x_lo - x_up);
            do
            {
                nIteration++;

                x_prev = x;
                x = root;
                x_new = x - (f / df);

                f_new = funct(x_new);
                if (x_new == x)
                {
                    if (x_new < x_lo) x_lo = x_new;
                    else if (x_new > x_up) x_up = x_new;
                    return new IterationResults(nIteration, x_lo, x_up, x_new, f_new);
                }
                df_new = (f_new - f) / (x_new - x);

                if (nIteration < 3)
                    root = x_new;
                else
                {
                    double u = (x - x_prev);
                    double v = (x_new - 2 * x + x_prev);

                    if (v == 0)
                        root = x_new;  // avoid division by zero
                    else
                        root = x_prev - u * u / v;  // accelerated value 

                    f_new = funct(root);
                    if (root != x)
                    {
                        df_new = (f_new - f) / (root - x);
                    }
                }

                f = f_new;
                df = df_new;

                if (x_new < x)
                {
                    x_lo = x_new;
                    x_up = x;
                }
                else
                {
                    x_lo = x;
                    x_up = x_new;
                }
            } while (nIteration < m_nMaxIt && !CheckConvergence(f_new, x_lo, x_up, root, x));

            return new IterationResults(nIteration, x_lo, x_up, root, f_new);
        }
    }
}
