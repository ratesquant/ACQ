using System;
using Microsoft.VisualStudio.TestTools.UnitTesting;
using ACQ.Math.Linalg;

namespace ACQ.Test
{
    [TestClass]
    public sealed class LinearAlgebraTests
    {
        private const double Tolerance = 1e-8;

        private static void AssertMatrixEqual(Matrix expected, Matrix actual, double tolerance = Tolerance)
        {
            Assert.AreEqual(expected.Rows, actual.Rows);
            Assert.AreEqual(expected.Columns, actual.Columns);

            for (int i = 0; i < expected.Rows; i++)
            {
                for (int j = 0; j < expected.Columns; j++)
                {
                    Assert.AreEqual(expected[i, j], actual[i, j], tolerance,
                        "Matrix mismatch at [{0},{1}]", i, j);
                }
            }
        }

        [TestMethod]
        public void Matrix_ConstructorsCreateExpectedShapes()
        {
            var zero = new Matrix(2, 3);
            var filled = new Matrix(2, 3, 7.0);
            var row = new Matrix(new[] { 1.0, 2.0, 3.0 }, true);
            var column = new Matrix(new[] { 1.0, 2.0, 3.0 }, false);

            Assert.AreEqual(2, zero.Rows);
            Assert.AreEqual(3, zero.Columns);
            Assert.AreEqual(7.0, filled[1, 2]);
            Assert.AreEqual(1, row.Rows);
            Assert.AreEqual(3, row.Columns);
            Assert.AreEqual(3, column.Rows);
            Assert.AreEqual(1, column.Columns);
            Assert.AreEqual(3.0, column[2, 0]);
        }

        [TestMethod]
        public void Matrix_CopyConstructorAndCopyOptionDoNotShareData()
        {
            var data = new[,] { { 1.0, 2.0 }, { 3.0, 4.0 } };
            var shallowCopy = new Matrix(data, false);
            var independentCopy = new Matrix(data, true);

            data[0, 0] = 99.0;

            Assert.AreEqual(99.0, shallowCopy[0, 0]);
            Assert.AreEqual(1.0, independentCopy[0, 0]);

            var clone = independentCopy.Clone();
            independentCopy[0, 0] = 42.0;
            Assert.AreEqual(1.0, clone[0, 0]);
        }

        [TestMethod]
        public void Matrix_ConstructorsRejectNullAndRaggedData()
        {
            Assert.ThrowsException<ArgumentNullException>(() => new Matrix((double[,])null));
            Assert.ThrowsException<ArgumentNullException>(() => new Matrix((double[])null));
            Assert.ThrowsException<ArgumentNullException>(() => new Matrix((double[][])null));

            var ragged = new[] { new[] { 1.0, 2.0 }, new[] { 3.0 } };
            Assert.ThrowsException<ArgumentException>(() => new Matrix(ragged));
        }

        [TestMethod]
        public void Matrix_EqualitySymmetrySubmatrixAndTransposeWork()
        {
            var symmetric = new Matrix(new[,] { { 1.0, 2.0 }, { 2.0, 5.0 } });
            var nonsymmetric = new Matrix(new[,] { { 1.0, 2.0 }, { 3.0, 5.0 } });

            Assert.IsTrue(symmetric.IsSymmetric);
            Assert.IsFalse(nonsymmetric.IsSymmetric);
            Assert.IsTrue(symmetric.Equals(symmetric.Clone()));
            Assert.IsFalse(symmetric.Equals(nonsymmetric));
            Assert.AreEqual(symmetric.GetHashCode(), symmetric.Clone().GetHashCode());

            var sub = nonsymmetric.Submatrix(0, 1, 1, 1);
            Assert.AreEqual(2.0, sub[0, 0]);
            Assert.AreEqual(5.0, sub[1, 0]);

            AssertMatrixEqual(new Matrix(new[,] { { 1.0, 3.0 }, { 2.0, 5.0 } }), nonsymmetric.Transpose());
        }

        [TestMethod]
        public void Matrix_ArithmeticOperationsAndScalarMultiplicationWork()
        {
            var a = new Matrix(new[,] { { 1.0, 2.0 }, { 3.0, 4.0 } });
            var b = new Matrix(new[,] { { 5.0, 6.0 }, { 7.0, 8.0 } });

            AssertMatrixEqual(new Matrix(new[,] { { 6.0, 8.0 }, { 10.0, 12.0 } }), a + b);
            AssertMatrixEqual(new Matrix(new[,] { { -4.0, -4.0 }, { -4.0, -4.0 } }), a - b);
            AssertMatrixEqual(new Matrix(new[,] { { -1.0, -2.0 }, { -3.0, -4.0 } }), -a);
            AssertMatrixEqual(new Matrix(new[,] { { 2.0, 4.0 }, { 6.0, 8.0 } }), 2.0 * a);
            AssertMatrixEqual(new Matrix(new[,] { { 19.0, 22.0 }, { 43.0, 50.0 } }), a * b);
        }

        [TestMethod]
        public void Matrix_NormsTraceAndRowPackedDataWork()
        {
            var a = new Matrix(new[,] { { 1.0, -2.0 }, { 3.0, 4.0 } });

            Assert.AreEqual(6.0, a.Norm1(), Tolerance);
            Assert.AreEqual(7.0, a.InfinityNorm(), Tolerance);
            Assert.AreEqual(System.Math.Sqrt(30.0), a.FrobeniusNorm(), Tolerance);
            Assert.AreEqual(5.0, a.Trace(), Tolerance);
            CollectionAssert.AreEqual(new[] { 1.0, -2.0, 3.0, 4.0 }, a.RowPackedData());
        }

        [TestMethod]
        public void Matrix_IndexAndSubmatrixMethodsRejectOutOfRangeIndexes()
        {
            var a = new Matrix(new[,] { { 1.0, 2.0 }, { 3.0, 4.0 } });

            Assert.IsFalse(a.CheckIndexes(-1, 0));
            Assert.IsFalse(a.CheckIndexes(0, 2));
            Assert.IsTrue(a.CheckIndexes(1, 1));
            Assert.ThrowsException<ArgumentException>(() => a.Submatrix(0, 2, 0, 1));
            Assert.ThrowsException<ArgumentException>(() => a.Submatrix(new[] { 0, 2 }, new[] { 0 }));
            Assert.ThrowsException<ArgumentException>(() => a.Submatrix(0, 1, new[] { 2 }));
            Assert.ThrowsException<ArgumentException>(() => a.Submatrix(new[] { 0, 2 }, 0, 1));
        }

        [TestMethod]
        public void Matrix_ArithmeticRejectsNullOrDimensionMismatch()
        {
            var a = new Matrix(new[,] { { 1.0, 2.0 }, { 3.0, 4.0 } });
            var mismatch = new Matrix(3, 2);

            Assert.ThrowsException<ArgumentNullException>(() => Matrix.Add(null, a));
            Assert.ThrowsException<ArgumentException>(() => Matrix.Add(a, mismatch));
            Assert.ThrowsException<ArgumentException>(() => Matrix.Multiply(a, mismatch));
        }

        [TestMethod]
        public void Matrix_DeterminantInverseAndSolveWork()
        {
            var a = new Matrix(new[,] { { 3.0, 1.0 }, { 1.0, 2.0 } });
            var b = new Matrix(new[,] { { 9.0 }, { 8.0 } });

            Assert.AreEqual(5.0, a.GetDeterminant(), Tolerance);
            AssertMatrixEqual(new Matrix(new[,] { { 0.4, -0.2 }, { -0.2, 0.6 } }), a.GetInverse(), 1e-10);

            var solution = a.Solve(b);
            AssertMatrixEqual(new Matrix(new[,] { { 2.0 }, { 3.0 } }), solution, 1e-10);
            AssertMatrixEqual(b, a * solution, 1e-10);
        }

        [TestMethod]
        public void LuDecomposition_FactorsSolveDeterminantAndSingularityWork()
        {
            var a = new Matrix(new[,] { { 3.0, 1.0 }, { 1.0, 2.0 } });
            var lu = new LuDecomposition(a);

            Assert.IsTrue(lu.IsNonSingular);
            Assert.IsFalse(lu.IsSingular);
            Assert.AreEqual(5.0, lu.GetDeterminant(), Tolerance);

            var reconstructed = lu.GetL() * lu.GetU();
            Assert.AreEqual(2, reconstructed.Rows);

            var b = new Matrix(new[,] { { 9.0 }, { 8.0 } });
            AssertMatrixEqual(new Matrix(new[,] { { 2.0 }, { 3.0 } }), lu.Solve(b), 1e-10);

            var singular = new LuDecomposition(new Matrix(new[,] { { 1.0, 2.0 }, { 2.0, 4.0 } }));
            Assert.IsTrue(singular.IsSingular);
            Assert.ThrowsException<InvalidOperationException>(() => singular.Solve(b));
            Assert.ThrowsException<ArgumentException>(() => new LuDecomposition(new Matrix(2, 3)).GetDeterminant());
        }

        [TestMethod]
        public void LuDecomposition_RejectsNullAndBadRightHandSide()
        {
            Assert.ThrowsException<ArgumentNullException>(() => new LuDecomposition(null));

            var lu = new LuDecomposition(Matrix.CreateIdentity(2));
            Assert.ThrowsException<ArgumentNullException>(() => lu.Solve(null));
            Assert.ThrowsException<ArgumentException>(() => lu.Solve(new Matrix(3, 1)));
        }

        [TestMethod]
        public void QrDecomposition_ReconstructsAndSolvesOverdeterminedSystem()
        {
            var a = new Matrix(new[,]
            {
                { 1.0, 0.0 },
                { 1.0, 1.0 },
                { 1.0, 2.0 }
            });
            var b = new Matrix(new[,] { { 1.0 }, { 2.0 }, { 2.0 } });
            var qr = new QrDecomposition(a);

            Assert.IsTrue(qr.IsFullRank);
            var q = qr.GetQ();
            var r = qr.GetR();
            AssertMatrixEqual(a, q * r, 1e-8);

            var x = qr.Solve(b);
            AssertMatrixEqual(new Matrix(new[,] { { 7.0 / 6.0 }, { 0.5 } }), x, 1e-8);
            var residual = a * x - b;
            Assert.AreEqual(2.0 / 3.0, residual.Norm1(), 1e-8);
        }

        [TestMethod]
        public void QrDecomposition_RejectsNullRankDeficientAndBadDimensions()
        {
            Assert.ThrowsException<ArgumentNullException>(() => new QrDecomposition(null));

            var rankDeficient = new QrDecomposition(new Matrix(new[,] { { 1.0, 2.0 }, { 2.0, 4.0 } }));
            Assert.IsFalse(rankDeficient.IsFullRank);
            Assert.ThrowsException<InvalidOperationException>(() => rankDeficient.Solve(new Matrix(2, 1)));

            var qr = new QrDecomposition(Matrix.CreateIdentity(2));
            Assert.ThrowsException<ArgumentNullException>(() => qr.Solve(null));
            Assert.ThrowsException<ArgumentException>(() => qr.Solve(new Matrix(3, 1)));
        }

        [TestMethod]
        public void CholeskyDecomposition_FactorsAndSolvesPositiveDefiniteMatrix()
        {
            var a = new Matrix(new[,] { { 4.0, 2.0 }, { 2.0, 3.0 } });
            var chol = new CholeskyDecomposition(a);

            Assert.IsTrue(chol.IsPositiveDefinite);
            var l = chol.GetL();
            AssertMatrixEqual(a, l * l.Transpose(), 1e-10);

            var b = new Matrix(new[,] { { 10.0 }, { 8.0 } });
            var x = chol.Solve(b);
            AssertMatrixEqual(new Matrix(new[,] { { 1.75 }, { 1.5 } }), x, 1e-10);
        }

        [TestMethod]
        public void CholeskyDecomposition_RejectsInvalidAndIndefiniteMatrices()
        {
            Assert.ThrowsException<ArgumentNullException>(() => new CholeskyDecomposition(null));
            Assert.ThrowsException<ArgumentException>(() => new CholeskyDecomposition(new Matrix(2, 3)));

            var indefinite = new CholeskyDecomposition(new Matrix(new[,] { { -1.0, 0.0 }, { 0.0, 1.0 } }));
            Assert.IsFalse(indefinite.IsPositiveDefinite);
            Assert.ThrowsException<InvalidOperationException>(() => indefinite.Solve(new double[] { 1.0, 1.0 }));

            var nonsymmetric = new CholeskyDecomposition(new Matrix(new[,] { { 4.0, 1.0 }, { 2.0, 3.0 } }), true);
            Assert.IsFalse(nonsymmetric.IsPositiveDefinite);
        }

        [TestMethod]
        public void SvDecomposition_ReconstructsAndSolvesFullRankMatrix()
        {
            var a = new Matrix(new[,] { { 3.0, 1.0 }, { 1.0, 3.0 } });
            var svd = new SvDecomposition(a);

            var u = svd.GetU();
            var s = svd.GetS();
            var v = svd.GetV();
            AssertMatrixEqual(a, u * s * v.Transpose(), 1e-8);

            Assert.AreEqual(2, svd.Rank());
            Assert.AreEqual(4.0, svd.Norm2(), 1e-8);
            Assert.IsTrue(svd.Cond() > 0.0);

            var b = new Matrix(new[,] { { 5.0 }, { 7.0 } });
            var x = svd.Solve(b);
            AssertMatrixEqual(new Matrix(new[,] { { 1.0 }, { 2.0 } }), x, 1e-8);

            var pinverse = svd.PseudoInverse();
            AssertMatrixEqual(a * pinverse * a, a, 1e-8);
        }

        [TestMethod]
        public void SvDecomposition_RankDeficientAndWideMatrixEdges()
        {
            Assert.ThrowsException<ArgumentNullException>(() => new SvDecomposition(null));
            Assert.ThrowsException<ArgumentException>(() => new SvDecomposition(new Matrix(2, 3)));

            var rankDeficient = new SvDecomposition(new Matrix(new[,] { { 1.0, 2.0 }, { 2.0, 4.0 } }));
            Assert.AreEqual(1, rankDeficient.Rank());
            var pinverse = rankDeficient.PseudoInverse();
            Assert.AreEqual(2, pinverse.Rows);
            Assert.AreEqual(2, pinverse.Columns);
        }

        [TestMethod]
        public void EigenvalueDecomposition_SymmetricAndNonsymmetricMatricesWork()
        {
            var symmetric = new EigenvalueDecomposition(new Matrix(new[,] { { 2.0, 1.0 }, { 1.0, 2.0 } }));
            Assert.AreEqual(1.0, symmetric.GetRealEigenvalues()[0], 1e-8);
            Assert.AreEqual(3.0, symmetric.GetRealEigenvalues()[1], 1e-8);

            var a = new Matrix(new[,] { { 2.0, 1.0 }, { 1.0, 2.0 } });
            var v = symmetric.GetV();
            var d = symmetric.GetD();
            AssertMatrixEqual(a * v, v * d, 1e-8);

            var nonsymmetric = new EigenvalueDecomposition(new Matrix(new[,] { { 1.0, 2.0 }, { 3.0, 4.0 } }));
            var a2 = new Matrix(new[,] { { 1.0, 2.0 }, { 3.0, 4.0 } });
            var v2 = nonsymmetric.GetV();
            var d2 = nonsymmetric.GetD();
            AssertMatrixEqual(a2 * v2, v2 * d2, 1e-8);

            Assert.ThrowsException<ArgumentNullException>(() => new EigenvalueDecomposition(null));
            Assert.ThrowsException<ArgumentException>(() => new EigenvalueDecomposition(new Matrix(2, 3)));
        }

        [TestMethod]
        public void Vector_CopyEqualityArithmeticAndDotProductWork()
        {
            var source = new[] { 1.0, 2.0, 3.0 };
            var a = new Vector(source, true);
            source[0] = 99.0;

            Assert.AreEqual(3, a.Size);
            Assert.AreEqual(1.0, a[0]);

            var shared = new Vector(source, false);
            Assert.AreEqual(99.0, shared[0]);

            var b = new Vector(new[] { 4.0, 5.0, 6.0 });
            var negate = -a;
            var scaled = 2.0 * a;
            var added = a + 2.0;

            Assert.AreEqual(-1.0, negate[0]);
            Assert.AreEqual(2.0, scaled[0]);
            Assert.AreEqual(3.0, added[0]);
            Assert.AreEqual(32.0, Vector.DotProduct(a, b), Tolerance);

            Assert.IsTrue(a.Equals(a.Clone()));
            Assert.IsFalse(a.Equals(null));
            Assert.IsFalse(a.Equals("not a vector"));
            Assert.AreEqual(a.GetHashCode(), a.Clone().GetHashCode());
        }

        [TestMethod]
        public void Vector_RejectsNullAndDimensionMismatch()
        {
            Assert.ThrowsException<ArgumentNullException>(() => new Vector((double[])null));
            Assert.ThrowsException<ArgumentNullException>(() => new Vector((Vector)null));
            Assert.ThrowsException<ArgumentNullException>(() => Vector.Negate(null));
            Assert.ThrowsException<ArgumentNullException>(() => Vector.Multiply(null, 2.0));

            Assert.ThrowsException<ArgumentException>(() =>
                Vector.DotProduct(new Vector(2), new Vector(3)));
        }

        [TestMethod]
        public void Matrix_MagicSquarePropertiesWork()
        {
            foreach (int n in new[] { 3, 4, 5, 6 })
            {
                var magic = Matrix.CreateMagic(n);
                Assert.AreEqual(n, magic.Rows);
                Assert.AreEqual(n, magic.Columns);

                double magicSum = (n * n * n + n) / 2.0;
                Assert.AreEqual(magicSum, magic.Trace(), Tolerance);
            }
        }
    }
}
