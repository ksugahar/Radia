"""Idle-host guard shared by standalone projection benchmarks."""

import json
import os
import subprocess
import time


def assert_idle_host():
    """Check between calls, outside timed intervals; never stop another job."""
    if os.name!='nt':
        raise RuntimeError('The idle-host probe currently requires Windows')
    for status in ('queued','in_progress'):
        runs=json.loads(subprocess.check_output(['gh','run','list','--repo','ksugahar/Radia',
            '--status',status,'--limit','1','--json','status'],text=True))
        if runs:
            raise RuntimeError('CI/preflight is active or queued; retry on an idle host')
    probe=r'''
$all=Get-CimInstance Win32_Process
$owned=@(OWNER_PID)
do {
    $previous=$owned.Count
    $owned+=@($all | Where-Object { $_.ParentProcessId -in $owned -and $_.ProcessId -notin $owned } | ForEach-Object ProcessId)
} while ($owned.Count -gt $previous)
$ids=@($all | Where-Object { $_.Name -match '^(python[\d.w]*|MATLAB|nvcc|ninja|cl|MSBuild|ngsolve)\.exe$' -and $_.ProcessId -notin $owned } | ForEach-Object ProcessId)
$before=@{}
foreach($pidValue in $ids) { $p=Get-Process -Id $pidValue -ErrorAction SilentlyContinue; if($p) { $before[$pidValue]=$p.CPU } }
Start-Sleep -Seconds 1
$busy=@(foreach($pidValue in $ids) { $p=Get-Process -Id $pidValue -ErrorAction SilentlyContinue; if($p -and $before.ContainsKey($pidValue) -and ($p.CPU-$before[$pidValue]) -gt 0.25) { $pidValue } })
ConvertTo-Json -InputObject $busy -Compress
'''.replace('OWNER_PID',str(os.getpid()))
    busy=json.loads(subprocess.check_output(['powershell','-NoProfile','-Command',probe],text=True))
    if busy:
        raise RuntimeError('Another numerical/build process is active; retry on an idle host')
    def gpu_util():
        values=subprocess.check_output(['nvidia-smi','--query-gpu=utilization.gpu',
            '--format=csv,noheader,nounits'],text=True)
        return max(float(v) for v in values.split())
    if gpu_util()>25:
        time.sleep(0.5)
        if gpu_util()>25:
            raise RuntimeError('GPU is busy outside this benchmark; retry on an idle host')
