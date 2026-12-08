// Port of the parameter definitions of soplex.h/.hpp (SoPlex 9.0.0). Copyright (c) 1996-2026 ZIB, Apache License 2.0.

namespace SoPlexSharp;

/// <summary>boolean parameters (C++ SoPlexBase::BoolParam)</summary>
public enum BoolParam
{
    /// <summary>should lifting be used to reduce range of nonzero matrix coefficients?</summary>
    Lifting = 0,
    /// <summary>should LP be transformed to equality form before a rational solve?</summary>
    EqTrans = 1,
    /// <summary>should dual infeasibility be tested in order to try to return a dual solution even if primal infeasible?</summary>
    TestDualInf = 2,
    /// <summary>should a rational factorization be performed after iterative refinement?</summary>
    RatFac = 3,
    /// <summary>should cycling solutions be accepted during iterative refinement?</summary>
    AcceptCycling = 4,
    /// <summary>apply rational reconstruction after each iterative refinement?</summary>
    RatRec = 5,
    /// <summary>round scaling factors for iterative refinement to powers of two?</summary>
    PowerScaling = 6,
    /// <summary>continue iterative refinement with exact basic solution if not optimal?</summary>
    RatFacJump = 7,
    /// <summary>use bound flipping also for row representation?</summary>
    RowBoundFlips = 8,
    /// <summary>use persistent scaling?</summary>
    PersistentScaling = 9,
    /// <summary>perturb the entire problem or only the relevant bounds of s single pivot?</summary>
    FullPerturbation = 10,
    /// <summary>re-optimize the original problem to get a proof (ray) of infeasibility/unboundedness?</summary>
    EnsureRay = 11,
    /// <summary>try to enforce that the optimal solution is a basic solution</summary>
    ForceBasic = 12,
    /// <summary>enable presolver SingletonCols in PaPILO?</summary>
    SimplifierSingletonCols = 13,
    /// <summary>enable presolver ConstraintPropagation in PaPILO?</summary>
    SimplifierConstraintPropagation = 14,
    /// <summary>enable presolver ParallelRowDetection in PaPILO?</summary>
    SimplifierParallelRowDetection = 15,
    /// <summary>enable presolver ParallelColDetection in PaPILO?</summary>
    SimplifierParallelColDetection = 16,
    /// <summary>enable presolver SingletonStuffing in PaPILO?</summary>
    SimplifierSingletonStuffing = 17,
    /// <summary>enable presolver DualFix in PaPILO?</summary>
    SimplifierDualFix = 18,
    /// <summary>enable presolver FixContinuous in PaPILO?</summary>
    SimplifierFixContinuous = 19,
    /// <summary>enable presolver DominatedCols in PaPILO?</summary>
    SimplifierDominatedCols = 20,
    /// <summary>enable iterative refinement ?</summary>
    IterativeRefinement = 21,
    /// <summary>adapt tolerances to the multiprecision used</summary>
    AdaptTolsToMultiprecision = 22,
    /// <summary>enable precision boosting ?</summary>
    PrecisionBoosting = 23,
    /// <summary>boosted solver start from last basis</summary>
    BoostedWarmStart = 24,
    /// <summary>try different settings when solve fails</summary>
    RecoveryMechanism = 25,
}

/// <summary>integer parameters (C++ SoPlexBase::IntParam)</summary>
public enum IntParam
{
    /// <summary>objective sense</summary>
    ObjSense = 0,
    /// <summary>type of computational form, i.e., column or row representation</summary>
    Representation = 1,
    /// <summary>type of algorithm, i.e., primal or dual</summary>
    Algorithm = 2,
    /// <summary>type of LU update</summary>
    FactorUpdateType = 3,
    /// <summary>maximum number of updates without fresh factorization</summary>
    FactorUpdateMax = 4,
    /// <summary>iteration limit (-1 if unlimited)</summary>
    IterLimit = 5,
    /// <summary>refinement limit (-1 if unlimited)</summary>
    RefLimit = 6,
    /// <summary>stalling refinement limit (-1 if unlimited)</summary>
    StallRefLimit = 7,
    /// <summary>display frequency</summary>
    DisplayFreq = 8,
    /// <summary>verbosity level</summary>
    Verbosity = 9,
    /// <summary>type of simplifier</summary>
    Simplifier = 10,
    /// <summary>type of scaler</summary>
    Scaler = 11,
    /// <summary>type of starter used to create crash basis</summary>
    Starter = 12,
    /// <summary>type of pricer</summary>
    Pricer = 13,
    /// <summary>type of ratio test</summary>
    RatioTester = 14,
    /// <summary>mode for synchronizing real and rational LP</summary>
    SyncMode = 15,
    /// <summary>mode for reading LP files</summary>
    ReadMode = 16,
    /// <summary>mode for iterative refinement strategy</summary>
    SolveMode = 17,
    /// <summary>mode for a posteriori feasibility checks</summary>
    CheckMode = 18,
    /// <summary>type of timer</summary>
    Timer = 19,
    /// <summary>mode for hyper sparse pricing</summary>
    HyperPricing = 20,
    /// <summary>minimum number of stalling refinements since last pivot to trigger rational factorization</summary>
    RatFacMinStalls = 21,
    /// <summary>maximum number of conjugate gradient iterations in least square scaling</summary>
    LeastSqMaxRounds = 22,
    /// <summary>mode for solution polishing</summary>
    SolutionPolishing = 23,
    /// <summary>print condition number during the solve</summary>
    PrintBasisMetric = 24,
    /// <summary>type of timer for statistics</summary>
    StatTimer = 25,
    /// <summary>maximum number of digits for the multiprecision type</summary>
    MultiprecisionLimit = 26,
    /// <summary>at max, after how many simplex pivots do we store the advanced and stable basis, 1 = every iterations</summary>
    StoreBasisSimplexFreq = 27,
}

/// <summary>real parameters (C++ SoPlexBase::RealParam)</summary>
public enum RealParam
{
    /// <summary>primal feasibility tolerance</summary>
    FeasTol = 0,
    /// <summary>dual feasibility tolerance</summary>
    OptTol = 1,
    /// <summary>general zero tolerance</summary>
    EpsilonZero = 2,
    /// <summary>zero tolerance used in factorization</summary>
    EpsilonFactorization = 3,
    /// <summary>zero tolerance used in update of the factorization</summary>
    EpsilonUpdate = 4,
    /// <summary>pivot zero tolerance used in factorization</summary>
    EpsilonPivot = 5,
    /// <summary>infinity threshold</summary>
    Infty = 6,
    /// <summary>time limit in seconds (INFTY if unlimited)</summary>
    TimeLimit = 7,
    /// <summary>lower limit on objective value</summary>
    ObjLimitLower = 8,
    /// <summary>upper limit on objective value</summary>
    ObjLimitUpper = 9,
    /// <summary>working tolerance for feasibility in floating-point solver during iterative refinement</summary>
    FpFeasTol = 10,
    /// <summary>working tolerance for optimality in floating-point solver during iterative refinement</summary>
    FpOptTol = 11,
    /// <summary>maximum increase of scaling factors between refinements</summary>
    MaxScaleIncr = 12,
    /// <summary>lower threshold in lifting (nonzero matrix coefficients with smaller absolute value will be reformulated)</summary>
    LiftMinVal = 13,
    /// <summary>upper threshold in lifting (nonzero matrix coefficients with larger absolute value will be reformulated)</summary>
    LiftMaxVal = 14,
    /// <summary>sparse pricing threshold (#violations &lt; dimension * SPARSITY_THRESHOLD activates sparse pricing)</summary>
    SparsityThreshold = 15,
    /// <summary>threshold on number of rows vs. number of columns for switching from column to row representations in auto mode</summary>
    RepresentationSwitch = 16,
    /// <summary>geometric frequency at which to apply rational reconstruction</summary>
    RatRecFreq = 17,
    /// <summary>minimal reduction (sum of removed rows/cols) to continue simplification</summary>
    MinRed = 18,
    /// <summary>refactor threshold for nonzeros in last factorized basis matrix compared to updated basis matrix</summary>
    RefacBasisNnz = 19,
    /// <summary>refactor threshold for fill-in in current factor update compared to fill-in in last factorization</summary>
    RefacUpdateFill = 20,
    /// <summary>refactor threshold for memory growth in factorization since last refactorization</summary>
    RefacMemFactor = 21,
    /// <summary>accuracy of conjugate gradient method in least squares scaling (higher value leads to more iterations)</summary>
    LeastSqAcrcy = 22,
    /// <summary>objective offset</summary>
    ObjOffset = 23,
    /// <summary>minimal Markowitz threshold to control sparsity/stability in LU factorization</summary>
    MinMarkowitz = 24,
    /// <summary>minimal modification threshold to apply presolve reductions</summary>
    SimplifierModifyRowFac = 25,
    /// <summary>factor by which the precision of the floating-point solver is multiplied</summary>
    PrecisionBoostingFactor = 26,
}

/// <summary>Class of parameter settings (C++ SoPlexBase::Settings).</summary>
public sealed class SoPlexSettings
{
    public const int BoolParamCount = 26;
    public const int IntParamCount = 28;
    public const int RealParamCount = 27;

    /// <summary>Metadata of the boolean parameters.</summary>
    public static class BoolParamInfo
    {
        public static readonly string[] Name = new string[BoolParamCount];
        public static readonly string[] Description = new string[BoolParamCount];
        public static readonly bool[] DefaultValue = new bool[BoolParamCount];

        static BoolParamInfo()
        {
            void Def(BoolParam p, string name, string desc, bool def)
            {
                Name[(int)p] = name;
                Description[(int)p] = desc;
                DefaultValue[(int)p] = def;
            }

            Def(BoolParam.Lifting, "lifting", "should lifting be used to reduce range of nonzero matrix coefficients?", false);
            Def(BoolParam.EqTrans, "eqtrans", "should LP be transformed to equality form before a rational solve?", false);
            Def(BoolParam.TestDualInf, "testdualinf", "should dual infeasibility be tested in order to try to return a dual solution even if primal infeasible?", false);
            Def(BoolParam.RatFac, "ratfac", "should a rational factorization be performed after iterative refinement?", true);
            Def(BoolParam.AcceptCycling, "acceptcycling", "should cycling solutions be accepted during iterative refinement?", false);
            Def(BoolParam.RatRec, "ratrec", "apply rational reconstruction after each iterative refinement?", true);
            Def(BoolParam.PowerScaling, "powerscaling", "round scaling factors for iterative refinement to powers of two?", true);
            Def(BoolParam.RatFacJump, "ratfacjump", "continue iterative refinement with exact basic solution if not optimal?", false);
            Def(BoolParam.RowBoundFlips, "rowboundflips", "use bound flipping also for row representation?", false);
            Def(BoolParam.PersistentScaling, "persistentscaling", "should persistent scaling be used?", true);
            Def(BoolParam.FullPerturbation, "fullperturbation", "should perturbation be applied to the entire problem?", false);
            Def(BoolParam.EnsureRay, "ensureray", "re-optimize the original problem to get a proof (ray) of infeasibility/unboundedness?", false);
            Def(BoolParam.ForceBasic, "forcebasic", "try to enforce that the optimal solution is a basic solution", false);
            Def(BoolParam.SimplifierSingletonCols, "simplifier_enable_singletoncols", "enable presolver SingletonCols in PaPILO", true);
            Def(BoolParam.SimplifierConstraintPropagation, "simplifier_enable_propagation", "enable presolver ConstraintPropagation in PaPILO", true);
            Def(BoolParam.SimplifierParallelRowDetection, "simplifier_enable_parallelrows", "enable presolver ParallelRowDetection in PaPILO", true);
            Def(BoolParam.SimplifierParallelColDetection, "simplifier_enable_parallelcols", "enable presolver ParallelColDetection in PaPILO", true);
            Def(BoolParam.SimplifierSingletonStuffing, "simplifier_enable_stuffing", "enable presolver SingletonStuffing in PaPILO", true);
            Def(BoolParam.SimplifierDualFix, "simplifier_enable_dualfix", "enable presolver DualFix in PaPILO", true);
            Def(BoolParam.SimplifierFixContinuous, "simplifier_enable_fixcontinuous", "enable presolver FixContinuous in PaPILO", true);
            Def(BoolParam.SimplifierDominatedCols, "simplifier_enable_domcol", "enable presolver DominatedCols in PaPILO", true);
            Def(BoolParam.IterativeRefinement, "iterative_refinement", "enable iterative refinement", true);
            Def(BoolParam.AdaptTolsToMultiprecision, "adapt_tols_to_multiprecision", "adapt tolerances to the multiprecision used", false);
            Def(BoolParam.PrecisionBoosting, "precision_boosting", "enable precision boosting", Spx.HasMpfr);
            Def(BoolParam.BoostedWarmStart, "boosted_warm_start", "if true, boosted solver starts from last basis, otherwise from slack basis", true);
            Def(BoolParam.RecoveryMechanism, "recovery_mechanism", "enable recovery mechanism for when the solve fails", false);
        }
    }

    /// <summary>Metadata of the integer parameters.</summary>
    public static class IntParamInfo
    {
        public static readonly string[] Name = new string[IntParamCount];
        public static readonly string[] Description = new string[IntParamCount];
        public static readonly int[] DefaultValue = new int[IntParamCount];
        public static readonly int[] Lower = new int[IntParamCount];
        public static readonly int[] Upper = new int[IntParamCount];

        static IntParamInfo()
        {
            void Def(IntParam p, string name, string desc, int lower, int upper, int def)
            {
                Name[(int)p] = name;
                Description[(int)p] = desc;
                Lower[(int)p] = lower;
                Upper[(int)p] = upper;
                DefaultValue[(int)p] = def;
            }

            const int intMax = int.MaxValue;

            Def(IntParam.ObjSense, "objsense", "objective sense (-1 - minimize, +1 - maximize)", -1, 1, SoPlexConst.ObjSenseMaximize);
            Def(IntParam.Representation, "representation", "type of computational form (0 - auto, 1 - column representation, 2 - row representation)", 0, 2, SoPlexConst.RepresentationAuto);
            Def(IntParam.Algorithm, "algorithm", "type of algorithm (0 - primal, 1 - dual)", 0, 1, SoPlexConst.AlgorithmDual);
            Def(IntParam.FactorUpdateType, "factor_update_type", "type of LU update (0 - eta update, 1 - Forrest-Tomlin update)", 0, 1, SoPlexConst.FactorUpdateTypeFt);
            Def(IntParam.FactorUpdateMax, "factor_update_max", "maximum number of LU updates without fresh factorization (0 - auto)", 0, intMax, 0);
            Def(IntParam.IterLimit, "iterlimit", "iteration limit (-1 - no limit)", -1, intMax, -1);
            Def(IntParam.RefLimit, "reflimit", "refinement limit (-1 - no limit)", -1, intMax, -1);
            Def(IntParam.StallRefLimit, "stallreflimit", "stalling refinement limit (-1 - no limit)", -1, intMax, -1);
            Def(IntParam.DisplayFreq, "displayfreq", "display frequency", 1, intMax, 200);
            Def(IntParam.Verbosity, "verbosity", "verbosity level (0 - error, 1 - warning, 2 - debug, 3 - normal, 4 - high, 5 - full)", 0, 5, SoPlexConst.VerbosityNormal);
            Def(IntParam.Simplifier, "simplifier", "simplifier (0 - off, 1 - auto, 2 - PaPILO, 3 - internal)", 0, 3, SoPlexConst.SimplifierInternal);
            Def(IntParam.Scaler, "scaler", "scaling (0 - off, 1 - uni-equilibrium, 2 - bi-equilibrium, 3 - geometric, 4 - iterated geometric, 5 - least squares, 6 - geometric-equilibrium)", 0, 6, SoPlexConst.ScalerBiequi);
            Def(IntParam.Starter, "starter", "crash basis generated when starting from scratch (0 - none, 1 - weight, 2 - sum, 3 - vector)", 0, 3, SoPlexConst.StarterOff);
            Def(IntParam.Pricer, "pricer", "pricing method (0 - auto, 1 - dantzig, 2 - parmult, 3 - devex, 4 - quicksteep, 5 - steep)", 0, 5, SoPlexConst.PricerAuto);
            Def(IntParam.RatioTester, "ratiotester", "method for ratio test (0 - textbook, 1 - harris, 2 - fast, 3 - boundflipping)", 0, 3, SoPlexConst.RatiotesterBoundFlipping);
            Def(IntParam.SyncMode, "syncmode", "mode for synchronizing real and rational LP (0 - store only real LP, 1 - auto, 2 - manual)", 0, 2, SoPlexConst.SyncModeOnlyReal);
            Def(IntParam.ReadMode, "readmode", "mode for reading LP files (0 - floating-point, 1 - rational)", 0, 1, SoPlexConst.ReadModeReal);
            Def(IntParam.SolveMode, "solvemode", "mode for iterative refinement strategy (0 - floating-point solve, 1 - auto, 2 - exact rational solve)", 0, 2, SoPlexConst.SolveModeAuto);
            Def(IntParam.CheckMode, "checkmode", "mode for a posteriori feasibility checks (0 - floating-point check, 1 - auto, 2 - exact rational check)", 0, 2, SoPlexConst.CheckModeAuto);
            Def(IntParam.Timer, "timer", "type of timer (1 - cputime, aka. usertime, 2 - wallclock time, 0 - no timing)", 0, 2, SoPlexConst.TimerCpu);
            Def(IntParam.HyperPricing, "hyperpricing", "mode for hyper sparse pricing (0 - off, 1 - auto, 2 - always)", 0, 2, SoPlexConst.HyperPricingAuto);
            Def(IntParam.RatFacMinStalls, "ratfac_minstalls", "minimum number of stalling refinements since last pivot to trigger rational factorization", 0, intMax, 2);
            Def(IntParam.LeastSqMaxRounds, "leastsq_maxrounds", "maximum number of conjugate gradient iterations in least square scaling", 0, intMax, 50);
            Def(IntParam.SolutionPolishing, "solution_polishing", "mode for solution polishing (0 - off, 1 - max basic slack, 2 - min basic slack)", 0, 2, SoPlexConst.PolishingOff);
            Def(IntParam.PrintBasisMetric, "printbasismetric", "print basis metric during the solve (-1 - off, 0 - condition estimate , 1 - trace, 2 - determinant, 3 - condition)", -1, 3, -1);
            Def(IntParam.StatTimer, "stattimer", "measure for statistics, e.g. factorization time (0 - off, 1 - user time, 2 - wallclock time)", 0, 2, 1);
            Def(IntParam.MultiprecisionLimit, "multiprecision_limit", "maximum number of digits for the multiprecision type", 50, intMax, 300);
            Def(IntParam.StoreBasisSimplexFreq, "storeBasisSimplexFreq", "at max, after how many simplex pivots do we store the advanced and stable basis, 1 = every iterations", 1, intMax, 10000);
        }
    }

    /// <summary>Metadata of the real parameters.</summary>
    public static class RealParamInfo
    {
        public static readonly string[] Name = new string[RealParamCount];
        public static readonly string[] Description = new string[RealParamCount];
        public static readonly double[] DefaultValue = new double[RealParamCount];
        public static readonly double[] Lower = new double[RealParamCount];
        public static readonly double[] Upper = new double[RealParamCount];

        static RealParamInfo()
        {
            void Def(RealParam p, string name, string desc, double lower, double upper, double def)
            {
                Name[(int)p] = name;
                Description[(int)p] = desc;
                Lower[(int)p] = lower;
                Upper[(int)p] = upper;
                DefaultValue[(int)p] = def;
            }

            const double inf = Spx.DefaultInfinity;

            Def(RealParam.FeasTol, "feastol", "primal feasibility tolerance", 0.0, 1.0, 1e-6);
            Def(RealParam.OptTol, "opttol", "dual feasibility tolerance", 0.0, 1.0, 1e-6);
            Def(RealParam.EpsilonZero, "epsilon_zero", "general zero tolerance", 0.0, 1.0, Spx.DefaultEpsZero);
            Def(RealParam.EpsilonFactorization, "epsilon_factorization", "zero tolerance used in factorization", 0.0, 1.0, Spx.DefaultEpsFactor);
            Def(RealParam.EpsilonUpdate, "epsilon_update", "zero tolerance used in update of the factorization", 0.0, 1.0, Spx.DefaultEpsUpdate);
            Def(RealParam.EpsilonPivot, "epsilon_pivot", "pivot zero tolerance used in factorization", 0.0, 1.0, Spx.DefaultEpsPivor);
            Def(RealParam.Infty, "infty", "infinity threshold", 1e10, 1e100, Spx.DefaultInfinity);
            Def(RealParam.TimeLimit, "timelimit", "time limit in seconds", 0.0, inf, inf);
            Def(RealParam.ObjLimitLower, "objlimit_lower", "lower limit on objective value", -inf, inf, -inf);
            Def(RealParam.ObjLimitUpper, "objlimit_upper", "upper limit on objective value", -inf, inf, inf);
            Def(RealParam.FpFeasTol, "fpfeastol", "working tolerance for feasibility in floating-point solver during iterative refinement", 0, 1.0, 1e-9);
            Def(RealParam.FpOptTol, "fpopttol", "working tolerance for optimality in floating-point solver during iterative refinement", 0, 1.0, 1e-9);
            Def(RealParam.MaxScaleIncr, "maxscaleincr", "maximum increase of scaling factors between refinements", 1.0, inf, 1e25);
            Def(RealParam.LiftMinVal, "liftminval", "lower threshold in lifting (nonzero matrix coefficients with smaller absolute value will be reformulated)", 0.0, 0.1, 0.000976562);
            Def(RealParam.LiftMaxVal, "liftmaxval", "lower threshold in lifting (nonzero matrix coefficients with smaller absolute value will be reformulated)", 10.0, inf, 1024.0);
            Def(RealParam.SparsityThreshold, "sparsity_threshold", "sparse pricing threshold (#violations < dimension * SPARSITY_THRESHOLD activates sparse pricing)", 0.0, 1.0, 0.6);
            Def(RealParam.RepresentationSwitch, "representation_switch", "threshold on number of rows vs. number of columns for switching from column to row representations in auto mode", 0.0, inf, 1.2);
            Def(RealParam.RatRecFreq, "ratrec_freq", "geometric frequency at which to apply rational reconstruction", 1.0, inf, 1.2);
            Def(RealParam.MinRed, "minred", "minimal reduction (sum of removed rows/cols) to continue simplification", 0.0, 1.0, 1e-4);
            Def(RealParam.RefacBasisNnz, "refac_basis_nnz", "refactor threshold for nonzeros in last factorized basis matrix compared to updated basis matrix", 1.0, 100.0, 10.0);
            Def(RealParam.RefacUpdateFill, "refac_update_fill", "refactor threshold for fill-in in current factor update compared to fill-in in last factorization", 1.0, 100.0, 5.0);
            Def(RealParam.RefacMemFactor, "refac_mem_factor", "refactor threshold for memory growth in factorization since last refactorization", 1.0, 10.0, 1.5);
            Def(RealParam.LeastSqAcrcy, "leastsq_acrcy", "accuracy of conjugate gradient method in least squares scaling (higher value leads to more iterations)", 1.0, inf, 1000.0);
            Def(RealParam.ObjOffset, "obj_offset", "objective offset to be used", -inf, inf, 0.0);
            Def(RealParam.MinMarkowitz, "min_markowitz", "minimal Markowitz threshold in LU factorization", 0.0001, 0.9999, 0.01);
            Def(RealParam.SimplifierModifyRowFac, "simplifier_modifyrowfac", "modify constraints when the number of nonzeros or rows is at most this factor times the number of nonzeros or rows before presolving", 0, 1, 1.0);
            Def(RealParam.PrecisionBoostingFactor, "precision_boosting_factor", "factor by which the precision of the floating-point solver is multiplied", 1.0, 10.0, 1.5);
        }
    }

    internal readonly bool[] _boolParamValues = new bool[BoolParamCount];
    internal readonly int[] _intParamValues = new int[IntParamCount];
    internal readonly double[] _realParamValues = new double[RealParamCount];

    /// <summary>default constructor initializing default settings</summary>
    public SoPlexSettings()
    {
        for (int i = 0; i < BoolParamCount; i++)
            _boolParamValues[i] = BoolParamInfo.DefaultValue[i];

        for (int i = 0; i < IntParamCount; i++)
            _intParamValues[i] = IntParamInfo.DefaultValue[i];

        for (int i = 0; i < RealParamCount; i++)
            _realParamValues[i] = RealParamInfo.DefaultValue[i];
    }

    /// <summary>copy constructor</summary>
    public SoPlexSettings(SoPlexSettings settings) => Assign(settings);

    /// <summary>assignment operator</summary>
    public SoPlexSettings Assign(SoPlexSettings settings)
    {
        Array.Copy(settings._boolParamValues, _boolParamValues, BoolParamCount);
        Array.Copy(settings._intParamValues, _intParamValues, IntParamCount);
        Array.Copy(settings._realParamValues, _realParamValues, RealParamCount);
        return this;
    }

    public bool this[BoolParam p] => _boolParamValues[(int)p];
    public int this[IntParam p] => _intParamValues[(int)p];
    public double this[RealParam p] => _realParamValues[(int)p];
}

/// <summary>Values of the integer parameters (C++ anonymous enums in SoPlexBase).</summary>
public static class SoPlexConst
{
    public const int ObjSenseMinimize = -1;
    public const int ObjSenseMaximize = 1;

    public const int RepresentationAuto = 0;
    public const int RepresentationColumn = 1;
    public const int RepresentationRow = 2;

    public const int AlgorithmPrimal = 0;
    public const int AlgorithmDual = 1;

    public const int FactorUpdateTypeEta = 0;
    public const int FactorUpdateTypeFt = 1;

    public const int VerbosityError = 0;
    public const int VerbosityWarning = 1;
    public const int VerbosityDebug = 2;
    public const int VerbosityNormal = 3;
    public const int VerbosityHigh = 4;
    public const int VerbosityFull = 5;

    public const int SimplifierOff = 0;
    public const int SimplifierInternal = 3;
    public const int SimplifierPapilo = 2;
    public const int SimplifierAuto = 1;

    public const int ScalerOff = 0;
    public const int ScalerUniequi = 1;
    public const int ScalerBiequi = 2;
    public const int ScalerGeo1 = 3;
    public const int ScalerGeo8 = 4;
    public const int ScalerLeastsq = 5;
    public const int ScalerGeoequi = 6;

    public const int StarterOff = 0;
    public const int StarterWeight = 1;
    public const int StarterSum = 2;
    public const int StarterVector = 3;

    public const int PricerAuto = 0;
    public const int PricerDantzig = 1;
    public const int PricerParmult = 2;
    public const int PricerDevex = 3;
    public const int PricerQuicksteep = 4;
    public const int PricerSteep = 5;

    public const int RatiotesterTextbook = 0;
    public const int RatiotesterHarris = 1;
    public const int RatiotesterFast = 2;
    public const int RatiotesterBoundFlipping = 3;

    public const int SyncModeOnlyReal = 0;
    public const int SyncModeAuto = 1;
    public const int SyncModeManual = 2;

    public const int ReadModeReal = 0;
    public const int ReadModeRational = 1;

    public const int SolveModeReal = 0;
    public const int SolveModeAuto = 1;
    public const int SolveModeRational = 2;

    public const int CheckModeReal = 0;
    public const int CheckModeAuto = 1;
    public const int CheckModeRational = 2;

    public const int TimerOff = 0;
    public const int TimerCpu = 1;
    public const int TimerWallclock = 2;

    public const int HyperPricingOff = 0;
    public const int HyperPricingAuto = 1;
    public const int HyperPricingOn = 2;

    public const int PolishingOff = 0;
    public const int PolishingIntegrality = 1;
    public const int PolishingFractionality = 2;

    /// <summary>default random seed</summary>
    public const uint DefaultRandomSeed = 0;
}
