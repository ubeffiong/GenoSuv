/*
 * Command-line options for the optional phylodynamic steps (BEAST skygrid, transmission trees), built from params.*.
 * Auto-loaded by Nextflow from <projectDir>/lib. Same rules as ToolArgs: numbers inside their limits, closed lists matched.
 */
class PhyloArgs {

    static String beast(Map p) {
        String model = ToolArgs.pick(p.beast_model, ['HKY', 'GTR'], 'HKY', 'beast_model')
        String clock = ToolArgs.pick(p.beast_clock, ['strict', 'relaxed'], 'strict', 'beast_clock')
        int grid = ToolArgs.num(p.beast_grid_points, 20, 3, 200, 'beast_grid_points')
        BigDecimal cut = ToolArgs.dec(p.beast_cutoff, 0, 0, 100000, 'beast_cutoff')
        int chain = ToolArgs.num(p.beast_chain, 10000000, 10000, 2000000000, 'beast_chain')
        int every = ToolArgs.num(p.beast_sample_every, 0, 0, 100000000, 'beast_sample_every')
        int seed = ToolArgs.num(p.beast_seed, 1, 1, 2147483647, 'beast_seed')
        BigDecimal burn = ToolArgs.dec(p.beast_burnin, 0.1, 0, 0.9, 'beast_burnin')
        int minDated = ToolArgs.num(p.beast_min_dated, 10, 4, 10000, 'beast_min_dated')
        BigDecimal span = ToolArgs.dec(p.beast_min_span_days, 30, 0, 36500, 'beast_min_span_days')
        String partial = ToolArgs.pick(p.beast_partial_dates, ['uncertainty', 'drop'], 'uncertainty', 'beast_partial_dates')
        String trait = ToolArgs.pick(p.beast_trait, ['none', 'state', 'region', 'lga', 'lineage'], 'none', 'beast_trait')
        int traitMin = ToolArgs.num(p.beast_trait_min_tips, 5, 2, 100, 'beast_trait_min_tips')
        String bssvs = Params.bool(p.beast_bssvs, true) ? '--bssvs' : '--no-bssvs'
        String jumps = Params.bool(p.beast_jumps, true) ? '--jumps' : '--no-jumps'
        BigDecimal minBf = ToolArgs.dec(p.beast_dta_min_bf, 3.0, 1.0, 1000.0, 'beast_dta_min_bf')
        "--model ${model} --clock ${clock} --grid-points ${grid} --cutoff ${cut.toPlainString()} --chain ${chain} --sample-every ${every} " +
        "--seed ${seed} --burnin ${burn.toPlainString()} --min-dated ${minDated} --min-span-days ${span.toPlainString()} --partial ${partial} " +
        "--trait ${trait} --trait-min-tips ${traitMin} ${bssvs} ${jumps} --dta-min-bf ${minBf.toPlainString()}"
    }

    static String transmission(Map p) {
        String method = ToolArgs.pick(p.transmission_method, ['transphylo', 'outbreaker2'], 'transphylo', 'transmission_method')
        int iter = ToolArgs.num(p.transmission_iterations, 5000, 500, 100000000, 'transmission_iterations')
        BigDecimal burn = ToolArgs.dec(p.transmission_burnin, 0.5, 0, 0.9, 'transmission_burnin')
        int seed = ToolArgs.num(p.transmission_seed, 1, 1, 2147483647, 'transmission_seed')
        int minTips = ToolArgs.num(p.transmission_min_tips, 5, 3, 10000, 'transmission_min_tips')
        BigDecimal gm = ToolArgs.dec(p.transmission_gen_mean, 10, 0.5, 365, 'transmission_gen_mean')
        BigDecimal gs = ToolArgs.dec(p.transmission_gen_sd, 5, 0.1, 365, 'transmission_gen_sd')
        BigDecimal sm = ToolArgs.dec(p.transmission_samp_mean, 12, 0.5, 365, 'transmission_samp_mean')
        BigDecimal ss = ToolArgs.dec(p.transmission_samp_sd, 6, 0.1, 365, 'transmission_samp_sd')
        "--method ${method} --iterations ${iter} --burnin ${burn.toPlainString()} --seed ${seed} --min-tips ${minTips} " +
        "--gen-mean ${gm.toPlainString()} --gen-sd ${gs.toPlainString()} --samp-mean ${sm.toPlainString()} --samp-sd ${ss.toPlainString()}"
    }
}
