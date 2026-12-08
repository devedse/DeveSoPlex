// Port of validation.h / validation.hpp (SoPlex 9.0.0): validation of the solution against an external solution.
// Copyright (c) 1996-2026 ZIB, Apache License 2.0.
using System.Numerics;

namespace SoPlexSharp;

/// <summary>Validates the result of a floating-point solve against an externally given objective value.</summary>
public sealed class Validation<R> where R : struct, INumber<R>
{
    /// <summary>should the soplex solution be validated?</summary>
    public bool Validate;

    /// <summary>external solution used for validation</summary>
    public string ValidateSolution = "";

    /// <summary>tolerance used for validation</summary>
    public R ValidateTolerance = Num<R>.From(1e-5);

    /// <summary>updates the external solution used for validation</summary>
    public bool UpdateExternalSolution(string solution)
    {
        Validate = true;
        ValidateSolution = solution;

        if (solution == "+infinity" || solution == "-infinity")
            return true;

        CParse.Strtod(solution, 0, out int end);
        return end >= solution.Length;
    }

    /// <summary>updates the tolerance used for validation</summary>
    public bool UpdateValidationTolerance(string tolerance)
    {
        ValidateTolerance = Num<R>.From(CParse.Strtod(tolerance, 0, out int end));
        return end >= tolerance.Length;
    }

    /// <summary>validates the soplex solution using the external solution</summary>
    public void ValidateSolveReal(SoPlexBase<R> soplex)
    {
        bool passedValidation = true;
        string reason = "";
        R objViolation;
        R maxBoundViolation = R.Zero;
        R maxRowViolation = R.Zero;
        R maxRedCostViolation = R.Zero;
        R maxDualViolation = R.Zero;
        R sol;

        OStream os = soplex.spxout.GetStream(SPxOut.Verbosity.Info1);

        if (ValidateSolution == "+infinity")
            sol = Num<R>.From(soplex.GetRealParam(RealParam.Infty));
        else if (ValidateSolution == "-infinity")
            sol = Num<R>.From(-soplex.GetRealParam(RealParam.Infty));
        else
            sol = Num<R>.From(CParse.Atof(ValidateSolution));

        objViolation = R.Abs(sol - soplex.ObjValueReal());

        // skip check in case presolving detected infeasibility/unboundedness
        if (soplex.Status == SPxSolverStatus.INForUNBD
            && (sol == Num<R>.From(soplex.GetRealParam(RealParam.Infty)) || sol == Num<R>.From(-soplex.GetRealParam(RealParam.Infty))))
            objViolation = R.Zero;

        if (!Spx.EQ(objViolation, R.Zero, ValidateTolerance))
        {
            passedValidation = false;
            reason += "Objective Violation; ";
        }

        if (soplex.Status == SPxSolverStatus.Optimal)
        {
            R eps = Num<R>.From(soplex.Tolerances.Epsilon);

            soplex.GetBoundViolation(out maxBoundViolation, out _);
            soplex.GetRowViolation(out maxRowViolation, out _);
            soplex.GetRedCostViolation(out maxRedCostViolation, out _);
            soplex.GetDualViolation(out maxDualViolation, out _);

            if (!Spx.LE(maxBoundViolation, ValidateTolerance, eps))
            {
                passedValidation = false;
                reason += "Bound Violation; ";
            }

            if (!Spx.LE(maxRowViolation, ValidateTolerance, eps))
            {
                passedValidation = false;
                reason += "Row Violation; ";
            }

            if (!Spx.LE(maxRedCostViolation, ValidateTolerance, eps))
            {
                passedValidation = false;
                reason += "Reduced Cost Violation; ";
            }

            if (!Spx.LE(maxDualViolation, ValidateTolerance, eps))
            {
                passedValidation = false;
                reason += "Dual Violation; ";
            }
        }

        os.Write("\n");
        os.Write("Validation          :");

        if (passedValidation)
            os.Write(" Success\n");
        else
        {
            char[] r = reason.ToCharArray();
            r[^2] = ']';
            os.Write(" Fail [" + new string(r) + "\n");
        }

        os.Write("   Objective        : ").Scientific().SetPrecision(8).Write(objViolation).Fixed().Write("\n");
        os.Write("   Bound            : ").Scientific().SetPrecision(8).Write(maxBoundViolation).Fixed().Write("\n");
        os.Write("   Row              : ").Scientific().SetPrecision(8).Write(maxRowViolation).Fixed().Write("\n");
        os.Write("   Reduced Cost     : ").Scientific().SetPrecision(8).Write(maxRedCostViolation).Fixed().Write("\n");
        os.Write("   Dual             : ").Scientific().SetPrecision(8).Write(maxDualViolation).Fixed().Write("\n");
    }
}
