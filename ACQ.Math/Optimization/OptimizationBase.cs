using System;

namespace ACQ.Math.Optimization
{
    public abstract class OptimizationBase
    {
        public delegate double ObjectiveFunction(double[] x);

        public int MaximumIterations { get; protected set; }
        public int IterationCount { get; protected set; }
        public int EvaluationCount { get; protected set; }

        protected OptimizationBase()
        {
            MaximumIterations = 0;
            IterationCount = 0;
            EvaluationCount = 0;
        }

        protected static void ValidateStartingPoint(double[] x)
        {
            if (x == null)
                throw new ArgumentNullException("x");
            if (x.Length == 0)
                throw new ArgumentException("Starting point must contain at least one value.", "x");
        }

        protected static void ValidateObjective(ObjectiveFunction objective)
        {
            if (objective == null)
                throw new ArgumentNullException("objective");
        }

        protected static void ValidateFiniteValues(double[] values, string parameterName)
        {
            if (values == null)
                throw new ArgumentNullException(parameterName);

            for (int i = 0; i < values.Length; i++)
            {
                if (Double.IsNaN(values[i]) || Double.IsInfinity(values[i]))
                    throw new ArgumentException("Values must be finite.", parameterName);
            }
        }
    }
}
