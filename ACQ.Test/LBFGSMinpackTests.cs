using System;
using Microsoft.VisualStudio.TestTools.UnitTesting;
using ACQ.Math.Optimization;

namespace ACQ.Test
{
    [TestClass]
    public sealed class LBFGSMinpackTests
    {
        private const double Tolerance = 1e-3;

        [TestMethod]
        public void LBFGS_MinimizesQuadraticWithoutGradient()
        {
            var control = new LBFGSControl
            {
                maxit = 500,
                ncorr = 7,
                ftol = 1e-12,
                xtol = 1e-12,
                gtol = 1e-10
            };
            var lbfgs = new LBFGS(                x =>
                {
                    double dx = x[0] - 3.0;

                double dy = x[1] + 2.0;
                return dx * dx + dy * dy;
            }, control);
            lbfgs.Silent = true;

            var initial = new[] { 0.0, 0.0 };
            double objective = lbfgs.Solve(initial);

            Assert.AreEqual(3.0, initial[0], 1e-3);
            Assert.AreEqual(-2.0, initial[1], 1e-3);
            Assert.AreEqual(0.0, objective, 1e-6);
            Assert.IsTrue(lbfgs.IterationCount >= 0);
            Assert.IsTrue(lbfgs.EvaluationCount > 0);
        }

        [TestMethod]
        public void LBFGS_MinimizesRosenbrockWithAnalyticalGradient()
        {
            var control = new LBFGSControl
            {
                maxit = 3000,
                ncorr = 7,
                ftol = 1e-12,
                xtol = 1e-12,
                gtol = 1e-8
            };
            int callbackCount = 0;

            var lbfgs = new LBFGS((x, g) =>
            {
                callbackCount++;
                double dx = x[0];
                double dy = x[1];
                g[0] = -2.0 * (1.0 - dx) - 400.0 * dx * (dy - dx * dx);
                g[1] = 200.0 * (dy - dx * dx);
                return 100.0 * (dy - dx * dx) * (dy - dx * dx)
                     + (1.0 - dx) * (1.0 - dx);
            }, control);
            lbfgs.Silent = true;

            var initial = new[] { -1.2, 1.0 };
            double objective = lbfgs.Solve(initial);

            Assert.AreEqual(1.0, initial[0], 0.02);
            Assert.AreEqual(1.0, initial[1], 0.02);
            Assert.AreEqual(0.0, objective, 1e-4);
            Assert.IsTrue(control.IsSuccessful);
            Assert.AreEqual(callbackCount, lbfgs.EvaluationCount);
            Assert.AreEqual(callbackCount, control.nfev);
        }

        [TestMethod]
        public void LBFGS_MinimizesNocedalExtendedRosenbrockBenchmark()
        {
            var control = new LBFGSControl
            {
                maxit = 5000,
                ncorr = 7,
                ftol = 1e-12,
                xtol = 1e-10,
                gtol = 1e-8
            };
            var lbfgs = new LBFGS((x, g) =>
            {
                Array.Clear(g, 0, g.Length);
                double objective = 0.0;
                for (int i = 0; i < x.Length; i += 2)
                {
                    double first = 1.0 - x[i];
                    double second = 10.0 * (x[i + 1] - x[i] * x[i]);
                    objective += first * first + second * second;
                    g[i] = -2.0 * (x[i] * 20.0 * second + first);
                    g[i + 1] = 20.0 * second;
                }
                return objective;
            }, control) { Silent = true };
            var initial = new double[10];
            for (int i = 0; i < initial.Length; i += 2)
            {
                initial[i] = -1.2;
                initial[i + 1] = 1.0;
            }

            double objectiveValue = lbfgs.Solve(initial);

            for (int i = 0; i < initial.Length; i++)
                Assert.AreEqual(1.0, initial[i], 1e-4);
            Assert.AreEqual(0.0, objectiveValue, 1e-8);
            Assert.IsTrue(control.IsSuccessful);
        }

        [TestMethod]
        public void LBFGS_StationaryInitialPointSucceedsWithoutStartingLineSearch()
        {
            int callbackCount = 0;
            var control = new LBFGSControl { gtol = 1e-10 };
            var lbfgs = new LBFGS((x, g) =>
            {
                callbackCount++;
                g[0] = 0.0;
                return 0.0;
            }, control);
            lbfgs.Silent = true;
            var initial = new[] { 4.0 };

            double objective = lbfgs.Solve(initial);

            Assert.AreEqual(4.0, initial[0]);
            Assert.AreEqual(0.0, objective);
            Assert.AreEqual(4, control.info);
            Assert.AreEqual(1, callbackCount);
            Assert.AreEqual(callbackCount, lbfgs.EvaluationCount);
            Assert.AreEqual(callbackCount, control.nfev);
        }

        [TestMethod]
        public void LBFGS_UsesRelativeStepTolerance()
        {
            var control = new LBFGSControl
            {
                maxit = 10,
                ftol = 0.0,
                xtol = 0.01,
                gtol = 0.0
            };
            var lbfgs = new LBFGS((x, g) =>
            {
                double difference = x[1] - 10.0;
                g[0] = 0.0;
                g[1] = 4.0 * difference * difference * difference;
                return difference * difference * difference * difference;
            }, control) { Silent = true };
            var initial = new[] { 1000.0, 0.0 };

            lbfgs.Solve(initial);

            Assert.AreEqual(2, control.info);
            Assert.AreEqual(1.0, initial[1], 1e-8);
        }

        [TestMethod]
        public void LBFGS_StopsAfterConfiguredMaximumIterations()
        {
            var control = new LBFGSControl
            {
                maxit = 1,
                ftol = 0.0,
                xtol = 0.0,
                gtol = 0.0
            };
            var lbfgs = new LBFGS((x, g) =>
            {
                double difference = x[0] - 10.0;
                g[0] = 2.0 * difference;
                return difference * difference;
            }, control) { Silent = true };
            var initial = new[] { 0.0 };

            lbfgs.Solve(initial);

            Assert.AreEqual(5, control.info);
            Assert.AreEqual(1, lbfgs.IterationCount);
            Assert.AreEqual(1, lbfgs.MaximumIterations);
            Assert.AreNotEqual(10.0, initial[0]);
        }

        [TestMethod]
        public void LBFGS_ValidatesNullAndEmptyInputs()
        {
            Assert.ThrowsException<ArgumentNullException>(() =>
                new LBFGS((LBFGS.func)null, new LBFGSControl()));

            var lbfgs = new LBFGS(x => x[0] * x[0], new LBFGSControl());
            lbfgs.Silent = true;

            Assert.ThrowsException<ArgumentNullException>(() => lbfgs.Solve(null));
            Assert.ThrowsException<ArgumentException>(() => lbfgs.Solve(new double[0]));

            var badControl = new LBFGSControl { ncorr = 0 };
            var bad = new LBFGS(x => x[0] * x[0], badControl);
            Assert.ThrowsException<ArgumentOutOfRangeException>(() => bad.Solve(new[] { 1.0 }));
        }

        [TestMethod]
        public void LBFGSB_MinimizesInsideBoxConstraints()
        {
            var control = new LBFGSControl
            {
                maxit = 1000,
                ncorr = 7,
                ftol = 1e-12,
                xtol = 1e-12,
                gtol = 1e-10
            };
            var lbfgsb = new LBFGSB(p =>
            {
                double dx = p[0] - 2.0;
                double dy = p[1] + 3.0;
                return dx * dx + dy * dy;
            }, control);
            lbfgsb.Silent = true;

            var x = new[] { 2.0, -3.0 };
            var lower = new[] { 1.0, -5.0 };
            var upper = new[] { 4.0, -1.0 };

            double objective = lbfgsb.Solve(x, lower, upper,
                new[] { 2, 2 });

            Assert.AreEqual(2.0, x[0], Tolerance);
            Assert.AreEqual(-3.0, x[1], Tolerance);
            Assert.AreEqual(0.0, objective, 1e-6);
            Assert.AreEqual(lbfgsb.EvaluationCount, control.nfev);
        }

        [TestMethod]
        public void LBFGSB_ProjectsStartingPointIntoBounds()
        {
            var control = new LBFGSControl
            {
                maxit = 100,
                ftol = 1e-12,
                xtol = 1e-12,
                gtol = 1e-10
            };
            var lbfgsb = new LBFGSB((x, g) =>
            {
                double difference = x[0] - 2.0;
                g[0] = 2.0 * difference;
                return difference * difference;
            }, control) { Silent = true };
            var initial = new[] { -5.0 };

            double objective = lbfgsb.Solve(initial, new[] { 0.0 }, new[] { 10.0 }, new[] { 2 });

            Assert.AreEqual(2.0, initial[0], Tolerance);
            Assert.AreEqual(0.0, objective, 1e-8);
            Assert.IsTrue(control.IsSuccessful);
            Assert.AreEqual(lbfgsb.EvaluationCount, control.nfev);
        }

        [TestMethod]
        public void LBFGSB_ConvergesAtActiveLowerBound()
        {
            var control = new LBFGSControl
            {
                maxit = 100,
                ftol = 1e-12,
                xtol = 1e-12,
                gtol = 1e-10
            };
            var lbfgsb = new LBFGSB((x, g) =>
            {
                double difference = x[0] + 2.0;
                g[0] = 2.0 * difference;
                return difference * difference;
            }, control) { Silent = true };
            var initial = new[] { 1.0 };

            double objective = lbfgsb.Solve(initial, new[] { 0.0 }, new[] { 5.0 }, new[] { 2 });

            Assert.AreEqual(0.0, initial[0]);
            Assert.AreEqual(4.0, objective, 1e-8);
            Assert.AreEqual(4, control.info);
        }

        [TestMethod]
        public void LBFGSB_StopsAfterConfiguredMaximumIterations()
        {
            var control = new LBFGSControl
            {
                maxit = 1,
                ftol = 0.0,
                xtol = 0.0,
                gtol = 0.0
            };
            var lbfgsb = new LBFGSB((x, g) =>
            {
                double difference = x[0] - 10.0;
                g[0] = 2.0 * difference;
                return difference * difference;
            }, control) { Silent = true };
            var initial = new[] { 0.0 };

            lbfgsb.Solve(initial, new[] { 0.0 }, new[] { 0.0 }, new[] { 0 });

            Assert.AreEqual(5, control.info);
            Assert.AreEqual(1, lbfgsb.IterationCount);
            Assert.AreEqual(1, lbfgsb.MaximumIterations);
            Assert.AreNotEqual(10.0, initial[0]);
        }

        [TestMethod]
        public void LBFGSB_ValidatesBoundsAndConstraintTypes()
        {
            var lbfgsb = new LBFGSB(x => x[0] * x[0], new LBFGSControl());
            lbfgsb.Silent = true;

            Assert.ThrowsException<ArgumentNullException>(() =>
                lbfgsb.Solve(new[] { 0.0 }, null, new[] { 1.0 }, new[] { 2 }));
            Assert.ThrowsException<ArgumentNullException>(() =>
                lbfgsb.Solve(null, new[] { 0.0 }, new[] { 1.0 }));
            Assert.ThrowsException<ArgumentException>(() =>
                lbfgsb.Solve(new[] { 0.0 }, new[] { 2.0 }, new[] { 1.0 }, new[] { 2 }));
            Assert.ThrowsException<ArgumentOutOfRangeException>(() =>
                lbfgsb.Solve(new[] { 0.0 }, new[] { 0.0 }, new[] { 1.0 }, new[] { 9 }));

            var invalidControl = new LBFGSControl { ncorr = 0 };
            var invalid = new LBFGSB(x => x[0] * x[0], invalidControl) { Silent = true };
            Assert.ThrowsException<ArgumentOutOfRangeException>(() =>
                invalid.Solve(new[] { 0.0 }, new[] { 0.0 }, new[] { 1.0 }));
        }

        [TestMethod]
        public void MinPack_FitsLinearDataAndSynchronizesCounts()
        {
            var independentValues = new[] { 0.0, 1.0, 2.0, 3.0, 4.0 };
            var observations = new[] { 1.0, 3.0, 5.0, 7.0, 9.0 };
            int callbackCount = 0;
            var data = new MinPackData(
                independentValues,
                observations,
                p =>
                {
                    callbackCount++;
                    return new[]
                    {
                        p[0] + p[1] * independentValues[0],
                        p[0] + p[1] * independentValues[1],
                        p[0] + p[1] * independentValues[2],
                        p[0] + p[1] * independentValues[3],
                        p[0] + p[1] * independentValues[4]
                    };
                });

            var control = new MinPackControl
            {
                maxcall = 100,
                ftol = 1e-12,
                xtol = 1e-12,
                gtol = 1e-12
            };
            var minpack = new MinPack { Silent = true };
            var parameters = new[] { 0.0, 0.0 };

            minpack.Solve(parameters, data, control);

            Assert.AreEqual(1.0, parameters[0], 1e-6);
            Assert.AreEqual(2.0, parameters[1], 1e-6);
            Assert.AreEqual(0.0, control.fnorm, 1e-6);
            Assert.IsTrue(control.IsSuccessful);
            Assert.AreEqual(control.nfev, callbackCount);
            Assert.AreEqual(control.nfev, minpack.EvaluationCount);
        }

        [TestMethod]
        public void MinPack_FindsLeastSquaresSolutionWithNonzeroResidual()
        {
            var independentValues = new[] { 0.0, 1.0, 2.0, 3.0, 4.0 };
            var observations = new[] { 1.0, 3.0, 6.0, 7.0, 10.0 };
            var data = new MinPackData(
                independentValues,
                observations,
                p => new[]
                {
                    p[0] + p[1] * independentValues[0],
                    p[0] + p[1] * independentValues[1],
                    p[0] + p[1] * independentValues[2],
                    p[0] + p[1] * independentValues[3],
                    p[0] + p[1] * independentValues[4]
                });
            var control = new MinPackControl
            {
                maxcall = 100,
                ftol = 1e-12,
                xtol = 1e-12,
                gtol = 1e-12
            };
            var minpack = new MinPack { Silent = true };
            var parameters = new[] { 0.0, 0.0 };

            minpack.Solve(parameters, data, control);

            Assert.AreEqual(1.0, parameters[0], 1e-5);
            Assert.AreEqual(2.2, parameters[1], 1e-5);
            Assert.AreEqual(System.Math.Sqrt(0.8), control.fnorm, 1e-5);
            Assert.IsTrue(control.IsSuccessful);
        }

        [TestMethod]
        public void MinPack_ValidatesDataAndControl()
        {
            var minpack = new MinPack { Silent = true };
            Assert.ThrowsException<ArgumentNullException>(() => minpack.Solve(null, null, null));

            var badData = new MinPackData(
                new[] { 0.0, 1.0 },
                new[] { 1.0 },
                p => new[] { p[0] });

            Assert.ThrowsException<ArgumentException>(() =>
                minpack.Solve(new[] { 0.0 }, badData, new MinPackControl()));

            var validData = new MinPackData(
                new[] { 0.0 },
                new[] { 1.0 },
                p => new[] { p[0] - 1.0 });

            var control = new MinPackControl { maxcall = 0 };
            Assert.ThrowsException<ArgumentOutOfRangeException>(() =>
                minpack.Solve(new[] { 0.0 }, validData, control));
        }

        [TestMethod]
        public void OptimizationBase_ProvidesSharedCountsAndValidation()
        {
            var lbfgs = new LBFGS(x => x[0] * x[0], new LBFGSControl());
            Assert.AreEqual(0, lbfgs.MaximumIterations);
            Assert.AreEqual(0, lbfgs.IterationCount);
            Assert.AreEqual(0, lbfgs.EvaluationCount);
        }
    }
}
