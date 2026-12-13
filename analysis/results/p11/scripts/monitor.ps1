param([int]$TargetPid, [string]$Log, [int]$MinAvailMB = 350)
# Logs the run's memory and the machine's available memory every 30 s.
# Stops the run if the machine's available memory falls below $MinAvailMB for 3 checks in a row.
"time,elapsed_s,rss_mb,private_mb,available_mb" | Out-File -Encoding utf8 $Log
$t0 = Get-Date; $low = 0
while ($true) {
    $p = Get-Process -Id $TargetPid -ErrorAction SilentlyContinue
    if (-not $p) { "# process $TargetPid ended" | Out-File -Append -Encoding utf8 $Log; break }
    $avail = [int](Get-Counter '\Memory\Available MBytes').CounterSamples.CookedValue
    $el = [int]((Get-Date) - $t0).TotalSeconds
    "{0},{1},{2},{3},{4}" -f (Get-Date -Format s), $el, [int]($p.WorkingSet64/1MB), [int]($p.PrivateMemorySize64/1MB), $avail | Out-File -Append -Encoding utf8 $Log
    if ($avail -lt $MinAvailMB) { $low++ } else { $low = 0 }
    if ($low -ge 3) { "# STOPPED: available memory below $MinAvailMB MB for 3 checks" | Out-File -Append -Encoding utf8 $Log; Stop-Process -Id $TargetPid -Force; break }
    Start-Sleep -Seconds 30
}
