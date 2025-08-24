using System.Numerics;
using System.Runtime.CompilerServices;

namespace ParabolaSolver;

public static class Solver
{
	/// <summary>
	/// Calculates vertices based on their lenghts and the Y-coordinate of the last vertex.
	/// </summary>
	public static void CalculateVertices(ReadOnlySpan<float> lenghts, float yLast, Span<Vector2> results)
	{
		// Проверка условия существования решения
		float sumL = 0;
		for (var i = 0; i < lenghts.Length; i++)
		{
			sumL += lenghts[i];
		}

		if (sumL <= yLast)
		{
			throw new ArgumentException("Sum of lengths must be greater than Y_n (no solution possible)");
		}

		// Находим коэффициент k
		var k = FindK(lenghts, yLast);

		// Заполняем результат
		results[0] = new Vector2(0, 0); // Начальная точка (0,0)
		float y_prev = 0;

		for (var i = 0; i < lenghts.Length; i++)
		{
			var d = FindDBisection(y_prev, lenghts[i], k);
			y_prev += d;
			var x = k * y_prev * y_prev;
			results[i + 1] = new Vector2(x, y_prev);
		}
	}

	/// <summary>
	/// Calculates the k coefficient of the parabola using the bisection method.
	/// </summary>
	public static float FindK(ReadOnlySpan<float> lengths, float yLast, float tolerance = 1e-10f, uint maxIterations = 100)
	{
		float kMin = 0;
		float kMax = 1;

		Span<float> tempBuffer = stackalloc float[lengths.Length];

		while (ComputeYn(lengths, kMax, tempBuffer) >= yLast) {
			kMax *= 2;
			if (kMax > 1e15) {
				throw new Exception("Failed to find valid k range");
			}
		}

		for (var i = 0; i < maxIterations; i++) {
			var kMid = (kMin + kMax) * 0.5f;
			var y_n_mid = ComputeYn(lengths, kMid, tempBuffer);

			if (Math.Abs(y_n_mid - yLast) < tolerance) {
				return kMid;
			}

			if (y_n_mid > yLast) {
				kMin = kMid;
			} else {
				kMax = kMid;
			}

			if (kMax - kMin < tolerance) {
				break;
			}
		}

		return (kMin + kMax) * 0.5f;
	}

	/// <summary>
	/// Calculates the Y-coordinate of the last vertex of a parabola with the given k coefficient.
	/// </summary>
	public static float ComputeYn(ReadOnlySpan<float> lenghts, float k, Span<float> tempBuffer)
	{
		float y = 0;

		for (var i = 0; i < lenghts.Length; i++) {
			var d = FindDBisection(y, lenghts[i], k);
			y += d;

			if (i < tempBuffer.Length) {
				tempBuffer[i] = y;
			}
		}
		return y;
	}

	/// <summary>
	/// Finds the increment for one segment using the bisection method.
	/// </summary>
	[MethodImpl(MethodImplOptions.AggressiveInlining)]
	public static float FindDBisection(float yPrev, float lVal, float k, float tolerance = 1e-10f, uint maxIterations = 100)
	{
		float low = 0;
		var high = lVal;
		var mid = lVal;

		if (Math.Abs(lVal) < tolerance) {
			return 0;
		}

		for (var i = 0; i < maxIterations; i++) {
			mid = (low + high) * 0.5f;

			var a = (2 * yPrev) + mid;
			var term = k * a;
			var f = (mid * mid * ((term * term) + 1)) - (lVal * lVal);

			if (Math.Abs(f) < tolerance || high - low < tolerance) {
				return mid;
			}

			if (f < 0) {
				low = mid;
			} else {
				high = mid;
			}
		}

		return mid;
	}
}
