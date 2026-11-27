"""Regression tests for recovery feedback and the supplied UI defaults."""
import unittest
import numpy as np
import pandas as pd
from numpy.testing import assert_allclose

import modell_parameterek as p
from mikrobiom_modell import DailyDose, Recovery, _System, dose_events, simulate
from ui_adatok import NAME, CFU, PERCENT, SELECTED, DRUG, DOSE, COUNT, DRUG_LABELS, microbiome_input, regimen_input


class RecoveryTests(unittest.TestCase):
    def test_ui_defaults(self):
        s = p.UI_SELECTED_SPECIES
        table = pd.DataFrame({NAME: [p.SPECIES[x] for x in s],
                              CFU: [p.UI_INITIAL_CFU_ML[x] if x == 'PA' else np.nan for x in s],
                              PERCENT: [p.UI_INITIAL_PERCENTAGES[x] for x in s]})
        init, others = microbiome_input(table, s, relative=True, log_scale=False)
        assert_allclose(list(init.values()), list(p.UI_INITIAL_CFU_ML.values()))
        self.assertAlmostEqual(others, p.UI_OTHERS_CFU_ML)
        table = pd.DataFrame([{SELECTED: on, DRUG: DRUG_LABELS[d], DOSE: mg, COUNT: count,
                               **{f'{day}. nap': day in active for day in range(1, p.UI_DURATION_DAYS+1)}}
                              for d, (on, mg, count, active) in p.UI_REGIMEN.items()])
        events = dose_events(regimen_input(table, p.UI_DURATION_DAYS), p.UI_DURATION_DAYS)
        self.assertEqual(len(events), 42)
        self.assertEqual(sum(e.drug == 'tobramycin' for e in events), 6)
        self.assertEqual(sum(e.drug == 'aztreonam' for e in events), 36)
        self.assertEqual(min(e.time_h for e in events), 72)
        self.assertEqual({e.mg for e in events if e.drug == 'aztreonam'}, {250.})
        self.assertEqual({e.mg for e in events if e.drug == 'tobramycin'}, {300.})

    def test_target_and_validation(self):
        r = Recovery()
        self.assertEqual(r.target(100, 100), 0)
        self.assertAlmostEqual(r.target(95, 100), 0)
        self.assertEqual(r.target(0, 100), 1)
        self.assertEqual(r.target(0, 0), 0)
        for kwargs in ({'pa_capacity_reduction': 1}, {'immune_multiplier': .5}, {'recovery_time_days': 0}):
            with self.assertRaises(ValueError):
                Recovery(**kwargs)

    def test_feedback_direction_and_timescale(self):
        model = p.build_model(('PA', 'SA'))
        system = _System(model, {'PA': 1e6, 'SA': 1e6})
        state = np.zeros(system.size)
        i = system.recovery_index
        state[0] = 0
        state[8] = 1e6
        state[i] = .5
        self.assertAlmostEqual(system.rhs(0, state)[i], .5/(7*24))
        state[0] = 1e6
        self.assertAlmostEqual(system.rhs(0, state)[i], -.5/(14*24))

    def test_no_pa_and_zero_initial_pa(self):
        for selected, initial in [(('SA',), {'SA': 1e6}), (('PA','SA'), {'PA':0., 'SA':1e6})]:
            model = p.build_model(selected)
            result = simulate(model, initial, (), duration_days=.1)
            assert_allclose(result.recovery_fraction, 0)
            assert_allclose(result.immune_clearance_h, model.immune_h)
            assert_allclose(result.effective_capacity_cfu_ml, np.broadcast_to(model.ecology.capacity_cfu_ml, result.effective_capacity_cfu_ml.shape))

    def test_independent_switches_and_output(self):
        initial = {'PA': 1e8}
        regimen = (DailyDose('tobramycin', 1, 600, 2),)
        for immunity, capacity in [(False,False),(True,False),(False,True),(True,True)]:
            model = p.build_model(('PA',), dynamic_immunity=immunity, dynamic_capacity=capacity)
            result = simulate(model, initial, regimen, duration_days=1)
            h = result.recovery_fraction
            self.assertTrue(np.all((h >= 0) & (h <= 1)))
            self.assertEqual(h[0], 0)
            if immunity or capacity:
                self.assertGreater(h.max(), 0)
            else:
                assert_allclose(h, 0)
            assert_allclose(result.immune_clearance_h, model.immune_h * (1+(p.IMMUNE_RECOVERY_MULTIPLIER-1)*h*immunity))
            assert_allclose(result.effective_capacity_cfu_ml[:,0], p.K_TABLE['PA'][0]*(1-p.PA_CAPACITY_REDUCTION*h*capacity))

if __name__ == '__main__':
    unittest.main()
