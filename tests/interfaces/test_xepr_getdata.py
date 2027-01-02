"""Exercise the Xepr acquisition script without a spectrometer."""

import runpy
import sys
import pytest
from pathlib import Path
from tempfile import TemporaryDirectory
from unittest.mock import MagicMock, Mock, patch


def test_missing_dataset():
    script = Path(__file__).resolve().parents[2] / 'interfaces/spinjet/Xepr_python/Xepr_getdata.py'
    api = Mock()
    xepr = api.Xepr.return_value
    experiment = MagicMock()
    xepr.XeprExperiment.return_value = experiment
    xepr.XeprDataset.return_value.datasetAvailable.return_value = False

    with TemporaryDirectory() as folder:
        args = [str(script), 'Signal', 'AWGTransient', str(Path(folder) / 'trace')]
        with patch.dict(sys.modules, XeprAPI=api), patch('os.popen'), \
                patch.object(sys, 'argv', args), patch.object(sys, 'path', sys.path.copy()):
            with pytest.raises(SystemExit) as error:
                runpy.run_path(str(script))
        assert error.value.code == 6
        experiment.aqExpRunAndWait.assert_called_once_with()
        assert not list(Path(folder).iterdir())
