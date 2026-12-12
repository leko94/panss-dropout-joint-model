# Keeps Windows awake while the analysis runs (the flag file exists), then lets it sleep again.
param([string]$flag)
$sig = '[DllImport("kernel32.dll")] public static extern uint SetThreadExecutionState(uint esFlags);'
$k = Add-Type -MemberDefinition $sig -Name KeepAwake -Namespace Win32 -PassThru
while (Test-Path $flag) { $k::SetThreadExecutionState([uint32]"0x80000001") | Out-Null; Start-Sleep -Seconds 30 }
$k::SetThreadExecutionState([uint32]"0x80000000") | Out-Null
