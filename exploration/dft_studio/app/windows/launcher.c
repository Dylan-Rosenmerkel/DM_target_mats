/* DFT Studio.exe: calls files\start.ps1 beside it, without a console window. */
#include <windows.h>
#include <wchar.h>

#define LONGEST 32768

static wchar_t folder[LONGEST], command[LONGEST];

int WINAPI wWinMain(HINSTANCE instance, HINSTANCE before, PWSTR arguments, int show)
{
    STARTUPINFOW start = {.cb = sizeof start};
    PROCESS_INFORMATION process;
    DWORD n = GetModuleFileNameW(NULL, folder, LONGEST);
    wchar_t *end = n && n < LONGEST ? wcsrchr(folder, L'\\') : NULL;
    int written;

    (void)instance, (void)before, (void)arguments, (void)show;
    if (end) {
        *end = 0;
        written = swprintf(command, LONGEST,
                           L"powershell.exe -NoProfile -ExecutionPolicy Bypass -STA -File \"%ls\\files\\start.ps1\"", folder);
        if (written > 0 && CreateProcessW(NULL, command, NULL, NULL, FALSE, CREATE_NO_WINDOW, NULL, folder, &start, &process)) {
            CloseHandle(process.hThread);
            CloseHandle(process.hProcess);
            return 0;
        }
    }
    MessageBoxW(NULL, L"DFT Studio could not start PowerShell, which is a part of Windows.", L"DFT Studio", MB_ICONERROR);
    return 1;
}
