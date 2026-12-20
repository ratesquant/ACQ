using System;
using Microsoft.VisualStudio.TestTools.UnitTesting;
using ACQ.Math.Random;

namespace ACQ.Test
{
    [TestClass]
    public sealed class RandomNumberTests
    {
        private sealed class SequenceGenerator : IRandomGenerator
        {
            private readonly double[] _values;
            private int _index;

            public SequenceGenerator(params double[] values)
            {
                _values = values;
            }

            public double NextDouble()
            {
                var value = _values[_index % _values.Length];
                _index++;
                return value;
            }

            public int Next()
            {
                return (int)(_index++ * 17);
            }
        }

        [TestMethod]
        public void MersenneTwister_DefaultSeedIsReproducible()
        {
            var first = new MersenneTwister();
            var second = new MersenneTwister();

            for (int i = 0; i < 1000; i++)
            {
                Assert.AreEqual(first.NextDouble(), second.NextDouble(), 0.0);
            }
        }

        [TestMethod]
        public void MersenneTwister_DifferentSeedsProduceDifferentStreams()
        {
            var first = new MersenneTwister(1);
            var second = new MersenneTwister(2);

            Assert.AreNotEqual(first.NextDouble(), second.NextDouble());
        }

        [TestMethod]
        public void MersenneTwister_ArraySeedsProduceReproducibleStreams()
        {
            var seed = new uint[] { 0x123U, 0x234U, 0x345U, 0x456U };
            var first = new MersenneTwister(seed);
            var second = new MersenneTwister(seed);

            for (int i = 0; i < 100; i++)
            {
                Assert.AreEqual(first.NextDouble(), second.NextDouble(), 0.0);
            }
        }

        [TestMethod]
        public void MersenneTwister_RejectsNullOrEmptyArraySeed()
        {
            Assert.ThrowsException<ArgumentNullException>(() => new MersenneTwister((uint[])null));
            Assert.ThrowsException<ArgumentException>(() => new MersenneTwister(new uint[0]));
        }

        [TestMethod]
        public void MersenneTwister_NextDoubleRemainsInHalfOpenInterval()
        {
            var rng = new MersenneTwister(12345);

            for (int i = 0; i < 10000; i++)
            {
                double value = rng.NextDouble();
                Assert.IsTrue(value >= 0.0);
                Assert.IsTrue(value < 1.0);
            }
        }

        [TestMethod]
        public void MersenneTwister_NextRemainsBelowTwoToThirtyOne()
        {
            var rng = new MersenneTwister(12345);

            for (int i = 0; i < 10000; i++)
            {
                int value = rng.Next();
                Assert.IsTrue(value >= 0);
                Assert.IsTrue(value < 0x7fffffff);
            }
        }

        [TestMethod]
        public void MersenneTwister_KnownSeedKnownValueIsStable()
        {
            var rng = new MersenneTwister(5489);
            Assert.AreEqual(0.814723691903055, rng.NextDouble(), 1e-14);
        }

        [TestMethod]
        public void MersenneTwister_RealMethodsReturnExpectedRanges()
        {
            var rng = new MersenneTwister(77);

            for (int i = 0; i < 1000; i++)
            {
                double real1 = rng.genrand_real1();
                double real2 = rng.genrand_real2();
                double real3 = rng.genrand_real3();
                double res53 = rng.genrand_res53();

                Assert.IsTrue(real1 >= 0.0 && real1 <= 1.0);
                Assert.IsTrue(real2 >= 0.0 && real2 < 1.0);
                Assert.IsTrue(real3 > 0.0 && real3 < 1.0);
                Assert.IsTrue(res53 >= 0.0 && res53 < 1.0);
            }
        }

        [TestMethod]
        public void BoxMuller_RejectsNullGeneratorAndNullSample()
        {
            Assert.ThrowsException<ArgumentNullException>(() => new BoxMuller(null));

            var box = new BoxMuller(new MersenneTwister(123));
            Assert.ThrowsException<ArgumentNullException>(() => box.Next((double[])null));
        }

        [TestMethod]
        public void BoxMuller_NextDoubleReturnsSpareAndProducesFiniteValues()
        {
            var box = new BoxMuller(new MersenneTwister(123));

            for (int i = 0; i < 1000; i++)
            {
                double value = box.NextDouble();
                Assert.IsFalse(Double.IsNaN(value));
                Assert.IsFalse(Double.IsInfinity(value));
            }
        }

        [TestMethod]
        public void BoxMuller_SampleAndEmptySampleWork()
        {
            var box = new BoxMuller(new MersenneTwister(456));
            var odd = new double[101];

            box.Next(odd);

            foreach (double value in odd)
            {
                Assert.IsFalse(Double.IsNaN(value));
                Assert.IsFalse(Double.IsInfinity(value));
            }

            var empty = new double[0];
            box.Next(empty);
        }

        [TestMethod]
        public void BoxMuller_StatisticalMeanAndVarianceAreNormalLike()
        {
            const int count = 20000;
            var box = new BoxMuller(new MersenneTwister(789));
            var sample = new double[count];

            box.Next(sample);

            double sum = 0.0;
            for (int i = 0; i < sample.Length; i++)
            {
                sum += sample[i];
            }
            double mean = sum / count;

            double variance = 0.0;
            for (int i = 0; i < sample.Length; i++)
            {
                variance += (sample[i] - mean) * (sample[i] - mean);
            }
            variance /= count;

            Assert.AreEqual(0.0, mean, 0.05);
            Assert.AreEqual(1.0, variance, 0.1);
        }

        [TestMethod]
        public void BoxMuller_NextDelegatesToUnderlyingGenerator()
        {
            var generator = new SequenceGenerator(0.25, 0.75);
            var box = new BoxMuller(generator);

            Assert.AreEqual(0, box.Next());
        }

        [TestMethod]
        public void BoxMuller_RejectsZeroRadiusAndExhaustsUnitCircleInput()
        {
            var sequence = new SequenceGenerator(0.5, 0.5, 0.25, 0.25);
            var box = new BoxMuller(sequence);

            double value = box.NextDouble();
            Assert.IsFalse(Double.IsNaN(value));
            Assert.IsFalse(Double.IsInfinity(value));
        }

        [TestMethod]
        public void RandomGeneratorsImplementExpectedRangeContracts()
        {
            IRandomGenerator mt = new MersenneTwister(2024);

            for (int i = 0; i < 1000; i++)
            {
                Assert.IsTrue(mt.NextDouble() >= 0.0);
                Assert.IsTrue(mt.NextDouble() < 1.0);
                Assert.IsTrue(mt.Next() >= 0);
                Assert.IsTrue(mt.Next() < 0x7fffffff);
            }
        }
    }
}
